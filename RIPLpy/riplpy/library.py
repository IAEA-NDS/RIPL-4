"""Release-scoped discovery and queries over existing RIPL readers."""

from copy import deepcopy
from dataclasses import dataclass, fields
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import islice
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import get_args
from zipfile import BadZipFile, ZipFile
import json
import os
import re
import sys

from . import config, integrity
from .collections import Nuclide, _plain_integer
from .elements import MAX_Z
from .exceptions import RIPLPyError
from . import densities, fission, gamma, levels, masses, optical, resonances


QUERY_SCHEMA_VERSION = '1.0'
CITATION_SCHEMA_VERSION = '1.0'


class QueryError(RIPLPyError):
    """A query failure with a machine-readable code."""

    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code


def _resolve_nuclide(selector):
    try:
        return Nuclide.parse(selector)
    except ValueError as exc:
        raise QueryError('invalid_query', str(exc)) from exc


def _citation_source(source):
    return {name: source[name] for name in ('dataset', 'model', 'file', 'member')
            if name in source}


def _citation(source, kind, records):
    return {
        'schema_version': CITATION_SCHEMA_VERSION,
        'library': 'ripl',
        'release': source['release'],
        'source': _citation_source(source),
        'checksum': {'algorithm': 'sha256', 'digest': source['sha256'],
                     'scope': 'archive_member' if 'member' in source else 'file'},
        'locator': {'kind': kind, 'records': records},
    }


def _result_digest(page):
    """Checksum the part of a page that a reader change could alter."""
    content = {name: page[name] for name in ('records', 'units', 'axes', 'next_offset')}
    return {
        'algorithm': 'sha256',
        'digest': sha256(json.dumps(content, sort_keys=True, separators=(',', ':'), allow_nan=False)
                         .encode('utf-8')).hexdigest(),
        'scope': 'records, units, axes and next_offset',
    }


def _record_locator(db, key, occurrence):
    if hasattr(key, 'Z'):
        native = {'Z': key.Z}
        if hasattr(key, 'A'):
            native['A'] = key.A
        if getattr(key, 'm', 0):
            native['m'] = key.m
    else:
        native = db._serialize_value(key)
    locator = {'key': native}
    if occurrence is not None:
        locator['occurrence'] = occurrence
    return locator


@dataclass(frozen=True)
class _Dataset:
    parser: object
    paths3: tuple[str, ...]
    paths4: tuple[str, ...]
    key: str = 'nuclide'
    model3: str | None = None
    model4: str | None = None
    archive4: str | None = None
    member4: str | None = None
    optical_key: str | None = None

    def paths(self, release: str) -> tuple[str, ...]:
        return self.paths3 if release == 'ripl3' else self.paths4


def _table(parser, key, *, ripl3=True, ripl4=True, flat=False, record_key='nuclide'):
    modern = config.DATA_FILES[key]
    legacy = config.RIPL3_DATA_FILES.get(key, modern)
    modern_paths = (str(Path(modern).parent.parent / Path(modern).name), modern) if flat else (modern,)
    return _Dataset(parser, (legacy,) if ripl3 else (), modern_paths if ripl4 else (), record_key)


def _optical_library(parser, key, record_key='integer'):
    return _Dataset(parser, *(tuple(files[key] for files in config.OPTICAL_FILE_SETS[release])
                              for release in ('ripl3', 'ripl4')), record_key, optical_key=key)


def _gamma_archive(parser, directory, filename):
    return _Dataset(
        parser, (), (f'gamma/{directory}/{filename}',),
        archive4=f'gamma/{directory}.zip', member4=f'{directory}/{filename}',
    )


_DATASETS = {
    'masses.ame20': _table(masses.ame20.Database, 'mass_ame20', ripl3=False),
    'masses.frdm1995': _table(masses.frdm95.Database, 'mass_frdm95', ripl4=False),
    'masses.frdm2012': _table(masses.frdm12.Database, 'mass_frdm12', ripl3=False),
    'masses.hfb14': _table(masses.hfb14.Database, 'mass_hfb14', ripl4=False),
    'masses.hfb27': _table(masses.hfb27.Database, 'mass_hfb27', ripl3=False),
    'masses.bskg3': _table(masses.bskg3.Database, 'mass_bskg3', ripl3=False),
    'masses.d1m': _table(masses.d1m.Database, 'mass_d1m', ripl3=False),
    'masses.ws4': _table(masses.ws4.Database, 'mass_ws4', ripl3=False),
    'masses.natab': _table(masses.ab.Database, 'abundances'),
    'masses.deformations': _table(masses.deformations.Database, 'deformations_gs_exp', ripl3=False),
    'levels.constant_temperature': _table(levels.ct.Database, 'levels_param'),
    'levels.discrete_levels': _table(levels.discrete.Database, 'discrete_levels'),
    'resonances.swave': _table(resonances.swave.Database, 'resonances_swave'),
    'resonances.pwave': _table(resonances.pwave.Database, 'resonances_pwave'),
    'densities.bsfg': _table(densities.bsfg.Database, 'densities_bsfg', ripl4=False),
    'densities.ct': _table(densities.ct.Database, 'densities_ct', ripl4=False),
    'densities.egsm': _table(densities.egsm.Database, 'densities_egsm'),
    'densities.egsm_norm': _table(densities.egsm_norm.Database, 'densities_egsm_norm', record_key='element'),
    'densities.shellcorr_ms': _table(densities.shell_corr.MS_Database, 'densities_shellcor_ms'),
    'densities.shellcorr_mk': _table(densities.shell_corr.MK_Database, 'densities_shellcor_mk', ripl4=False),
    'densities.hfb': _Dataset(densities.hfb.Database, tuple(
        path + '/z{Z:03d}.tab' for path in config.RIPL3_DATA_DIRS['densities_hfb']
    ), ()),
    **{
        f'densities.{name}': _Dataset(
            getattr(densities, name).Database, (),
            tuple(path + '/z{Z:03d}.tab' for path in config.RIPL4_DATA_DIRS[f'densities_{name}']),
        )
        for name in ('bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb')
    },
    'fission.empirical_barriers': _table(fission.empirical.Database, 'fission_barriers_empirical'),
    'fission.empirical_barriers_new': _table(fission.empirical.Database, 'fission_barriers_empirical_new', ripl4=False),
    'fission.hfb_barriers': _table(fission.hfb.Database, 'fission_barriers_hfb', ripl4=False),
    'fission.bskg3_barriers': _table(fission.bskg3.Database, 'fission_barriers_bskg3', ripl3=False),
    'fission.d1m_barriers': _table(fission.d1m.Database, 'fission_barriers_d1m', ripl3=False),
    'fission.empire_barriers': _table(fission.empire.Database, 'fission_barriers_empire', ripl3=False),
    'gamma.theory_gdr': _table(gamma.gdr.Database, 'gdr_parameters_theor', ripl4=False),
    'gamma.legacy_experimental_gdr': _table(gamma.legacy_exp.Database, 'gdr_parameters_exp', ripl4=False),
    'gamma.experiment_slo_errors': _Dataset(gamma.exp.SLO_Database, tuple(
        config.RIPL3_DATA_FILES[key] for key in (
            'gdr_parameters_errors_exp_slo', 'gdr_parameters_recommended_exp_slo_plain'
        )), _table(gamma.exp.SLO_Database, 'gdr_parameters_errors_exp_slo', flat=True).paths4,
        model3='SLO', model4='SLO'),
    'gamma.experiment_mlo_errors': _Dataset(gamma.exp.SMLO_Database, tuple(
        config.RIPL3_DATA_FILES[key] for key in (
            'gdr_parameters_errors_exp_smlo', 'gdr_parameters_recommended_exp_smlo_plain'
        )), (), model3='MLO'),
    'gamma.experiment_smlo_errors': _Dataset(gamma.exp.SMLO_Database, (),
        _table(gamma.exp.SMLO_Database, 'gdr_parameters_errors_exp_smlo', flat=True).paths4,
        model4='SMLO'),
    'gamma.experiment_slo': _table(gamma.exp.SLO_Database, 'gdr_parameters_recommended_exp_slo', ripl3=False, flat=True),
    'gamma.experiment_smlo': _table(gamma.exp.SMLO_Database, 'gdr_parameters_recommended_exp_smlo', ripl3=False, flat=True),
    'gamma.experiment_systematics_slo': _table(gamma.systematics.Database, 'gdr_parameters_systematics_slo', ripl3=False, flat=True),
    'gamma.experiment_systematics_smlo': _table(gamma.systematics.Database, 'gdr_parameters_systematics_smlo', ripl3=False, flat=True),
    'gamma.gsf': _Dataset(gamma.gsf.Database, (config.RIPL3_DATA_FILES['gsf_data'],), ()),
    'gamma.d1m_e1': _gamma_archive(gamma.d1m.Database, 'd1m', 'z{Z:03d}_e1'),
    'gamma.d1m_m1': _gamma_archive(gamma.d1m.Database, 'd1m', 'z{Z:03d}_m1'),
    'gamma.smlo_e1': _gamma_archive(
        gamma.smlo_e1.Database, 'smlo_E1', 'fe1_the_{Z:03d}_{A:03d}_photoabs_h_SMLO.dat'
    ),
    'gamma.smlo_m1': _gamma_archive(gamma.smlo_m1.Database, 'smlo_M1', 'z{Z:03d}_m1'),
    'gamma.tlo': _Dataset(gamma.tlo.Database, (), ('gamma/tlo/FE1_z{Z:03d}.dat',)),
    'optical.index': _optical_library(optical.index.read_index, 'om_index'),
    'optical.deformations': _table(optical.deformations.read_deformations, 'om_deformations', record_key='compound'),
    'optical.references': _optical_library(optical.references.read_references, 'om_references'),
    'optical.potentials': _optical_library(optical.omp.OMPDatabase, 'om_parameter_u'),
}

_ALIASES = {
    'masses.frdm12': 'masses.frdm2012',
    'masses.frdm95': 'masses.frdm1995',
    'levels.ct': 'levels.constant_temperature',
    'levels.discrete': 'levels.discrete_levels',
    'fission.bskg3': 'fission.bskg3_barriers',
}


# Describe these records without loading an example. Coupled-channel potentials
# have every field of a spherical potential plus the target isotopes.
_ENTRY_TYPES = {
    gamma.gsf.Database: gamma.gsf.PacketEntry,
    optical.index.read_index: optical.index.IndexEntry,
    optical.deformations.read_deformations: optical.deformations.DeformationEntry,
    optical.references.read_references: optical.references.Reference,
    optical.omp.OMPDatabase: optical.coupled_channel.CoupledChannelOMP,
}

_NESTED_TYPES = {
    (levels.discrete.LevelEntry, 'levels'): levels.core.DiscreteLevelInfo,
    (levels.discrete.LevelEntry, 'gammas'): levels.core.DiscreteGamma,
    (levels.core.DiscreteLevelInfo, 'decay_modes'): levels.core.DecayMode,
}


def _schema_fields(entry):
    if entry is None:
        return {}
    descriptions = {}
    for parent in reversed(entry.__mro__):
        descriptions.update(vars(parent).get('_field_info', {}))
    field_types = ({field.name: field.type for field in fields(entry)}
                   if hasattr(entry, '__dataclass_fields__') else dict.fromkeys(descriptions, 'packet'))
    result = {}
    for name, field_type in field_types.items():
        description = descriptions.get(name, '')
        unit = re.search(r'\[([^\[\]]+)\]$', description)
        field = {
            'type': getattr(field_type, '__name__', str(field_type)),
            'description': description,
            'unit': unit.group(1) if unit else None,
        }
        nested = _NESTED_TYPES.get((entry, name))
        if nested is None:
            nested = next((candidate for candidate in (field_type, *get_args(field_type))
                           if hasattr(candidate, '__dataclass_fields__')
                           and hasattr(candidate, '_field_info')), None)
        if nested is not None:
            field['fields'] = _schema_fields(nested)
        result[name] = field
    return result


# Meaning and unit of the column labels in the T field of photon strengths.
_STRENGTH_COLUMNS = {
    'gamma.d1m_e1': ('initial_excitation_energy', 'MeV'),
    'gamma.d1m_m1': ('temperature_limit', None),
    'gamma.smlo_e1': ('nuclear_temperature', 'MeV'),
    'gamma.smlo_m1': ('temperature_limit', None),
}


def _schema(spec, dataset):
    entry = _ENTRY_TYPES.get(spec.parser) or getattr(spec.parser, 'entry', None)
    result = _schema_fields(entry)
    if spec.parser is gamma.d1m.Database:
        other_strength = 'fM1' if dataset == 'gamma.d1m_e1' else 'fE1'
        result.pop(other_strength, None)
        result.pop(f'{other_strength}_T', None)
    elif spec.parser is gamma.gsf.Database:
        result['fE1']['unit'] = gamma.gsf.LEGACY_UNIT  # This dataset is RIPL-3 only.
    elif spec.parser is levels.discrete.Database:
        # Database._export_mapping also supplies the nuclide key as n.
        result['n'] = dict(result['nucleus'])
    return result


def _partition_selectors(patterns):
    return [key for key in ('Z', 'A') if any(f'{{{key}:' in path for path in patterns)]


def _axes(dataset, schema, present=None):
    blocks = [name for name in ('positive_parity', 'negative_parity')
              if name in schema and (present is None or name in present)]
    if blocks:
        return {
            'energy': {'quantity': 'excitation_energy', 'unit': 'MeV',
                       'fields': [f'{name}.U' for name in blocks]},
            'spin': {'fields': [f'{name}.spin_labels' for name in blocks]},
        }
    if 'U' in schema and (present is None or 'U' in present):
        result = {'energy': {'quantity': 'photon_energy', 'unit': 'MeV', 'fields': ['U']}}
        if 'T' in schema and (present is None or 'T' in present):
            quantity, unit = _STRENGTH_COLUMNS[dataset]
            result['columns'] = {'fields': ['T'], 'quantity': quantity, 'unit': unit}
        return result
    return {}


def _units(schema, present=None, prefix=''):
    units = {}
    for name, field in schema.items():
        if present is not None and name not in present:
            continue
        path = f'{prefix}{name}'
        if field['unit']:
            units[path] = field['unit']
        if 'fields' in field:
            units.update(_units(field['fields'], prefix=f'{path}.'))
    return units


@lru_cache(maxsize=32)
def _load_file(parser, path, signature, member=None, expected_sha256=None):
    if member is None:
        digest = _file_digest(path, signature)
        _verify_digest(digest, expected_sha256)
        db = _parse_database(parser, path)
    else:
        # Use the member's basename because several readers determine the
        # format and multipolarity from it. No archive paths are extracted.
        with ZipFile(path) as archive, TemporaryDirectory() as directory:
            try:
                info = archive.getinfo(member)
            except KeyError as exc:
                raise QueryError('missing_file', f'Archive member {member} is missing.') from exc
            if info.file_size > 64 * 1024 * 1024:
                raise QueryError('source_too_large', f'Archive member {member} exceeds 64 MiB.')
            payload = archive.read(info)
            digest = sha256(payload).hexdigest()
            _verify_digest(digest, expected_sha256)
            staged = Path(directory) / Path(member).name
            staged.write_bytes(payload)
            db = _parse_database(parser, staged)
    if _signature(path) != signature:
        raise QueryError('source_changed', f'Source changed while loading {path.name}.')
    return db, digest


def _parse_database(parser, path):
    try:
        with integrity.checked_by_caller():  # query() reports on the source file.
            if isinstance(parser, type):
                db = parser()
                db.load(str(path))
                return db
            return parser(str(path))
    except (FileNotFoundError, QueryError):
        raise
    except Exception as exc:
        # Legacy readers can raise arbitrary exceptions for malformed data.
        raise QueryError('source_unreadable', f'Could not read {path.name}.') from exc


@lru_cache(maxsize=32)
def _file_digest(path, signature):
    with path.open('rb') as source:
        checksum = sha256()
        for chunk in iter(lambda: source.read(1024 * 1024), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


@lru_cache(maxsize=32)
def _integrity_note(path, signature, label, release, checksum_files):
    """Say if a source file is not as it was published for its release or last saved.

    Describing a changed file means reading it again, so the answer is kept.
    ``checksum_files`` is the state of the checksum files that can cover the
    file: a long-running process checks again when one is written or removed.
    """
    return integrity.check(str(path), digest=_file_digest(path, signature), label=label, release=release)[1]


def _verify_digest(digest, expected_sha256):
    if expected_sha256 is not None and digest != expected_sha256:
        raise QueryError('source_changed', 'Source checksum does not match.')


def _signature(path):
    stat = path.stat()
    return stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _serialize(db, key, entry, selected, energy, parity, spin):
    record = db._export_mapping(key, entry)
    energy_found = False
    if 'U' in record and energy is not None:
        lo, hi = energy
        indices = [i for i, u in enumerate(record['U']) if lo <= u <= hi]
        energy_found = bool(indices)
        for name in ('U', 'fE1', 'fE1_T', 'fM1', 'fM1_T'):
            if name in record:
                record[name] = [record[name][i] for i in indices]
    if energy is not None or parity is not None or spin is not None:
        wanted = [f'{parity}_parity'] if parity is not None else ['positive_parity', 'negative_parity']
        if wanted[0] in record and all(record.get(name) is None for name in wanted):
            raise QueryError('source_unreadable', f'The source has no readable level density for {key!r}.')
        for name in ('positive_parity', 'negative_parity'):
            block = record.get(name)
            if parity is not None and name != f'{parity}_parity':
                record.pop(name, None)
            elif block is not None:
                block = dict(db._entry_as_mapping(block))
                if energy is not None:
                    lo, hi = energy
                    indices = [i for i, u in enumerate(block['U']) if lo <= u <= hi]
                    energy_found = energy_found or bool(indices)
                    for field in ('U', 'T', 'Ncumul', 'rho_obs', 'rho_tot', 'rho_J'):
                        values = block[field]
                        block[field] = [values[i] for i in indices] if values else []
                if spin is not None:
                    labels = block['spin_labels']
                    if not labels:
                        raise QueryError('spin_labels_missing', 'Source does not identify its spin columns.')
                    positions = [i for i, label in enumerate(labels) if Fraction(label) == spin]
                    if not positions:
                        raise QueryError('record_not_found', 'Requested spin is not tabulated.')
                    block['spin_labels'] = [labels[i] for i in positions]
                    block['rho_J'] = [[row[i] if i < len(row) else None for i in positions]
                                      for row in block['rho_J']]
                record[name] = block
    if selected is not None:
        selected = set(selected)
        strengths = selected & {'fE1', 'fE1_T', 'fM1', 'fM1_T'}
        if strengths:
            selected.add('U')
        if strengths & {'fE1_T', 'fM1_T'}:
            selected.add('T')
        record = {name: value for name, value in record.items()
                  if name in selected or name in ('n', 'element', 'reference')}
    if energy is not None and not energy_found:
        record['slice_status'] = 'empty_slice'
    if isinstance(key, (int, tuple)):
        record = {'key': key, **record}
    try:
        # Query pages have the same JSON representation in Python and over the
        # wire, including integer keys used for discrete level transitions.
        return json.loads(json.dumps(db._serialize_value(record), allow_nan=False))
    except (TypeError, ValueError) as exc:
        raise QueryError('invalid_source_value', 'A source record cannot be represented as JSON.') from exc


@dataclass(frozen=True)
class RiplLibrary:
    """An independent view of a RIPL installation, queried on demand."""

    path: Path
    release: str

    @classmethod
    def open(cls, path=None, version='auto'):
        """Open a directory without loading data or changing global settings."""
        if path is None:
            path = config.get_path()
            if not path:
                if os.environ.get('RIPL_LOCATION'):
                    raise QueryError('invalid_installation', 'RIPL_LOCATION does not identify a directory.')
                raise QueryError('invalid_installation', 'Set RIPL_LOCATION or provide a RIPL directory.')
        root = Path(path).expanduser().absolute()
        if not root.is_dir():
            raise QueryError('invalid_installation', f'RIPL directory does not exist: {root}')
        try:
            release = config._normalize_version(version)
        except ValueError as exc:
            raise QueryError('unknown_release', str(exc)) from exc
        if release is None:
            detected = config.detect_versions(root)
            if not detected:
                raise QueryError('unknown_release', 'Cannot detect the release. Specify ripl3 or ripl4.')
            if len(detected) != 1:
                raise QueryError('ambiguous_release', 'This tree contains RIPL-3 and RIPL-4 markers. Specify a release.')
            release = detected[0]
        else:
            try:
                config.check_version(root, release)
            except ValueError as exc:
                raise QueryError('release_mismatch', str(exc)) from exc
        return cls(root, release)

    @staticmethod
    def _dataset_id(dataset):
        if not isinstance(dataset, str):
            raise QueryError('invalid_query', 'Dataset ID must be a string.')
        dataset = _ALIASES.get(dataset, dataset)
        if dataset not in _DATASETS:
            raise QueryError('unknown_dataset', f'Unknown dataset: {dataset}')
        return dataset

    def _spec(self, dataset):
        return _DATASETS[self._dataset_id(dataset)]

    def _paths(self, spec):
        """Return the candidate source files of a dataset in this installation."""
        if spec.optical_key:
            return (config.select_optical_files(self.path, (self.release,))[spec.optical_key],)
        return spec.paths(self.release)

    def dataset(self, dataset):
        """Bind a dataset ID to this installation without loading source files."""
        return RiplDataset(self, self._dataset_id(dataset))

    def list_datasets(self, section=None):
        """List catalog entries and local availability without parsing files."""
        if section is not None and (
                not isinstance(section, str)
                or not any(name.startswith(section + '.') for name in _DATASETS)):
            raise QueryError('unknown_section', f'Unknown section: {section}')
        return [self.describe_dataset(name) for name in sorted(_DATASETS)
                if section is None or name.startswith(section + '.')]

    def _check_references(self, dataset, db, keys):
        """Say if the reference numbers of the optical index lead to other papers.

        This is so for the files of RIPL-4 without optical/om-summary-2026. The
        check needs the index and the reference list. Returns the warnings, and
        the name and checksum of the file that ``dataset`` was compared with.
        """
        other = {'optical.index': 'optical.references', 'optical.references': 'optical.index'}.get(dataset)
        if other is None:
            return [], None
        name = self._paths(_DATASETS[other])[0]
        path = self.path / name
        try:
            companion, digest = _load_file(_DATASETS[other].parser, path, _signature(path))
        except (OSError, ValueError, TypeError, IndexError):
            return [f"The reference numbers of the optical potentials could not be checked, because {name} is "
                    "missing or cannot be read. They can lead to another author's paper. Take the citation from "
                    "header.reference of optical.potentials."], None
        compared = {'file': Path(name).as_posix(), 'sha256': digest}
        index, references = (db, companion) if dataset == 'optical.index' else (companion, db)
        unmatched = set(index.unmatched_references(references))
        if not (unmatched if dataset == 'optical.references' else unmatched.intersection(keys)):
            return [], compared
        return [f"{len(unmatched)} of {len(index.data)} optical potentials have a reference number that leads to "
                "another author's paper, because this RIPL tree lacks optical/om-summary-2026. Take the citation "
                "from header.reference of optical.potentials."], compared

    def verify(self):
        """Compare every data file of this installation with the published files.

        Returns the number of intact files and lists of those that are
        ``changed``, ``missing``, ``older`` (an earlier published version),
        ``saved`` (written by RIPLpy and unchanged since) or ``unknown``. ``ok`` is
        false if a file is changed or missing.
        """
        return integrity.verify(str(self.path), self.release)

    def describe_dataset(self, dataset):
        """Return fields, release coverage and local availability."""
        dataset = self._dataset_id(dataset)
        spec = _DATASETS[dataset]
        patterns = self._paths(spec)
        required = _partition_selectors(patterns)
        matches = any(
            any(f.is_file() for f in self.path.glob(re.sub(r'\{[ZA]:03d\}', '[0-9][0-9][0-9]', p)))
            if required else (self.path / p).is_file()
            for p in patterns
        )
        if not matches and self.release == 'ripl4' and spec.archive4:
            matches = (self.path / spec.archive4).is_file()
        status = 'available' if matches else 'missing_file' if patterns else 'not_in_release'
        return {**_describe(dataset, spec), 'release': self.release,
                'status': status, 'partitioned_by': required[-1] if required else None,
                'required_selectors': required}

    def query(self, dataset, *, Z=None, A=None, nuclide=None, identifier=None, fields=None,
              all_fits=True, offset=0, limit=50, energy=None, parity=None,
              expected_sha256=None, spin=None):
        """Return a page of records with a citation and replay manifest."""
        from . import __version__

        dataset = self._dataset_id(dataset)
        spec = _DATASETS[dataset]
        patterns = self._paths(spec)
        if not patterns:
            raise QueryError('not_in_release', f'{dataset} is unavailable in {self.release}.')
        Z, A, identifier, limit, offset = map(_plain_integer, (Z, A, identifier, limit, offset))
        if (type(offset) is not int or offset < 0 or
                type(limit) is not int or not 1 <= limit <= 500):
            raise QueryError('invalid_query', 'Use offset >= 0 and 1 <= limit <= 500.')
        if type(all_fits) is not bool:
            raise QueryError('invalid_query', 'all_fits must be a boolean.')
        if expected_sha256 is not None and (
                not isinstance(expected_sha256, str)
                or re.fullmatch(r'[0-9a-f]{64}', expected_sha256) is None):
            raise QueryError('invalid_query', 'Use a lowercase SHA-256 checksum.')
        if nuclide is not None:
            if (Z is not None or A is not None or identifier is not None
                    or spec.key not in ('nuclide', 'compound')):
                raise QueryError('invalid_query', 'Use nuclide alone with a nuclide-keyed dataset.')
            nucleus = _resolve_nuclide(nuclide)
            Z, A = nucleus.Z, nucleus.A
        if (Z is not None and (type(Z) is not int or not 0 <= Z <= MAX_Z)
                or A is not None and (type(A) is not int or Z is None or A < 0 or 0 < A < Z)
                or identifier is not None and (type(identifier) is not int or spec.key != 'integer')
                or (Z is not None and spec.key == 'integer')
                or (A is not None and spec.key == 'element')):
            raise QueryError('invalid_query', 'The lookup key does not match this dataset.')
        schema = _schema(spec, dataset)
        spin_label = spin
        if energy is not None or parity is not None or spin is not None:
            if 'positive_parity' not in schema and (spin is not None or parity is not None or 'U' not in schema):
                raise QueryError('invalid_query', 'This dataset does not support the requested slice.')
            if parity not in (None, 'positive', 'negative'):
                raise QueryError('invalid_query', 'Use positive or negative parity.')
            if spin is not None:
                if not isinstance(spin, str) or not re.fullmatch(r'\d+(?:/2)?', spin):
                    raise QueryError('invalid_query', 'Specify spin as a string such as "2" or "3/2".')
                spin = Fraction(spin)
            if energy is not None and (
                    not isinstance(energy, (list, tuple)) or len(energy) != 2
                    or any(type(v) not in (int, float) or not isfinite(v) for v in energy)
                    or energy[0] > energy[1]):
                raise QueryError('invalid_query', 'Energy must be an increasing pair in MeV.')
        if fields is not None and (
                not isinstance(fields, (list, tuple)) or
                any(not isinstance(name, str) or name not in schema for name in fields)):
            raise QueryError('invalid_query', 'Select fields listed by describe_dataset().')
        required = _partition_selectors(patterns)
        selectors = {'Z': Z, 'A': A}
        if any(selectors[key] is None for key in required):
            raise QueryError(
                'invalid_query', f'This dataset requires {" and ".join(required)} to select its source file.'
            )

        paths = [self.path / pattern.format(Z=Z, A=A) for pattern in patterns]
        path = next((p for p in paths if p.is_file()), None)
        member = None
        if path is None and self.release == 'ripl4' and spec.archive4:
            archive = self.path / spec.archive4
            if archive.is_file():
                path = archive
                member = spec.member4.format(Z=Z, A=A)
        if path is None:
            raise QueryError('missing_file', f'No source file for {dataset} in this installation.')

        relative = path.relative_to(self.path).as_posix()
        try:
            signature = _signature(path)
            db, digest = _load_file(spec.parser, path, signature, member, expected_sha256)
            # The check covers the whole file, also when the page cites one member of a ZIP archive.
            note = _integrity_note(path, signature, relative, self.release,
                                   integrity.checksum_files_state(str(path)))
        except FileNotFoundError as exc:
            raise QueryError('missing_file', f'Source file for {dataset} is missing.') from exc
        except (OSError, ValueError, TypeError, IndexError, BadZipFile) as exc:
            raise QueryError('source_unreadable', f'Could not read source file for {dataset}.') from exc
        if identifier is not None:
            keys = [identifier] if identifier in db.data else []
        elif A is not None and spec.key == 'nuclide':
            nucleus = Nuclide(Z=Z, A=A)
            keys = [nucleus] if nucleus in db.data else []
        else:
            keys = [key for key in db.data if
                    (Z is None or getattr(key, 'Z', key[0] if isinstance(key, tuple) else None) == Z)
                    and (A is None or (isinstance(key, tuple) and key[1] == A))]
            keys.sort(key=lambda k: (k.Z, getattr(k, 'A', 0)) if hasattr(k, 'Z') else k)
        if not keys and (A is not None or identifier is not None):
            raise QueryError('record_not_found', f'No matching record in {dataset}.')

        def matches():
            for key in keys:
                value = db.data[key]
                if all_fits and hasattr(db, 'get_fits'):
                    yield from ((key, fit, i) for i, fit in enumerate(db.get_fits(key)))
                elif isinstance(value, list):
                    yield from ((key, entry, i) for i, entry in enumerate(value))
                else:
                    # A reader can select its first or last source fit as primary.
                    fits = db.get_fits(key) if hasattr(db, 'get_fits') else ()
                    occurrence = next((i for i, fit in enumerate(fits) if fit is value), None)
                    yield key, value, occurrence

        start = min(offset, sys.maxsize - limit - 1)  # islice accepts no more.
        found = list(islice(matches(), start, start + limit + 1))
        rows = found[:limit]
        model = spec.model3 if self.release == 'ripl3' else spec.model4
        source = {
            'dataset': dataset, 'release': self.release, 'riplpy_version': __version__,
            'model': model or dataset.split('.', 1)[1],
            'file': relative, 'sha256': digest,
            **({'member': member} if member is not None else {}),
        }
        locators = [_record_locator(db, key, occurrence) for key, _, occurrence in rows]
        citation = _citation(source, spec.key, locators)
        records = [_serialize(db, key, entry, fields, energy, parity, spin)
                   for key, entry, _ in rows]
        present = {name for record in records for name, value in record.items() if value is not None}
        page = {
            'schema_version': QUERY_SCHEMA_VERSION,
            'records': records,
            **({'status': 'empty_slice'} if records and
               all(row.get('slice_status') == 'empty_slice' for row in records) else {}),
            'next_offset': offset + limit if len(found) > limit else None,
            'units': _units(schema, present),
            'axes': _axes(dataset, schema, present),
            'source': source,
            'citation': citation,
            'manifest': {
                'schema_version': QUERY_SCHEMA_VERSION,
                'operation': 'query_records',
                'reader': {'name': 'riplpy', 'version': __version__},
                'source': dict(source),
                'citation': deepcopy(citation),
                'query': {'dataset': dataset, 'Z': Z, 'A': A, 'identifier': identifier,
                          'fields': list(fields) if fields is not None else None,
                          'all_fits': all_fits, 'offset': offset, 'limit': limit,
                          'energy': list(energy) if energy is not None else None,
                          'parity': parity, 'spin': spin_label},
            },
        }
        notes, compared = self._check_references(dataset, db, [key for key, *_ in rows])
        if note:
            notes.insert(0, note)
        if compared:
            page['manifest']['references'] = compared
        if notes:
            page['warnings'] = notes
            page['manifest']['warnings'] = list(notes)
            for note in notes:
                integrity.warn(note)
        page['manifest']['result'] = _result_digest(page)
        return page

    def replay(self, manifest):
        """Re-run a page query and compare it with what the manifest recorded.

        The source bytes and the returned values are checked separately. A
        different reader version can return other numbers from unchanged source
        bytes, which raises ``result_changed``. The returned page carries a
        ``verification`` entry. Its ``result`` is ``not_recorded`` when the
        manifest was saved without a result checksum, so only the source bytes
        were confirmed.

        The optical index and its reference list are checked against each other.
        For these two datasets, ``references`` says whether the other file is
        ``verified``, ``changed``, ``missing`` or, in a manifest of an earlier
        version, ``not_recorded``. The warnings of the saved page are kept when
        the other file is changed or missing.
        """
        if not isinstance(manifest, dict) or manifest.get('schema_version') != QUERY_SCHEMA_VERSION:
            raise QueryError('invalid_manifest', 'Unsupported or missing manifest schema version.')
        source, query = manifest.get('source'), manifest.get('query')
        allowed = {'dataset', 'Z', 'A', 'identifier', 'fields', 'all_fits', 'offset',
                   'limit', 'energy', 'parity', 'spin'}
        if (not isinstance(source, dict) or not isinstance(query, dict)
                or query.keys() - allowed or not isinstance(query.get('dataset'), str)
                or query['dataset'] != source.get('dataset')
                or not isinstance(source.get('sha256'), str)
                or re.fullmatch('[0-9a-f]{64}', source['sha256']) is None):
            raise QueryError('invalid_manifest', 'Manifest must identify a dataset, query and source checksum.')
        if source.get('release') != self.release:
            raise QueryError('source_changed', 'Manifest belongs to a different RIPL release.')
        citation = manifest.get('citation')
        if {'operation', 'reader', 'citation'} & manifest.keys():
            reader = manifest.get('reader')
            locator = citation.get('locator') if isinstance(citation, dict) else None
            if (manifest.get('operation') != 'query_records'
                    or not isinstance(source.get('riplpy_version'), str)
                    or reader != {'name': 'riplpy', 'version': source['riplpy_version']}
                    or not isinstance(locator, dict)
                    or not isinstance(locator.get('records'), list)
                    or _citation(source, locator.get('kind'), locator['records']) != citation):
                raise QueryError('invalid_manifest', 'Manifest has inconsistent reader or citation metadata.')
        recorded = manifest.get('result')
        if 'result' in manifest and (
                not isinstance(recorded, dict) or recorded.get('algorithm') != 'sha256'
                or not isinstance(recorded.get('digest'), str)
                or re.fullmatch('[0-9a-f]{64}', recorded['digest']) is None):
            raise QueryError('invalid_manifest', 'Manifest has an unusable result checksum.')
        compared, saved_warnings = manifest.get('references'), manifest.get('warnings', [])
        if ('references' in manifest and (
                not isinstance(compared, dict) or compared.keys() != {'file', 'sha256'}
                or not all(isinstance(value, str) for value in compared.values()))
                or not isinstance(saved_warnings, list)
                or not all(isinstance(note, str) for note in saved_warnings)):
            raise QueryError('invalid_manifest', 'Manifest has unusable warnings or reference metadata.')
        page = self.query(**query, expected_sha256=source['sha256'])
        if _citation_source(page['source']) != _citation_source(source):
            raise QueryError('source_changed', 'Manifest points to a different source file, member or model.')
        if citation is not None and page['citation']['locator'] != citation['locator']:
            raise QueryError('invalid_manifest', 'Manifest points to different records than the replayed query.')
        if recorded is not None and recorded != page['manifest']['result']:
            raise QueryError(
                'result_changed',
                'The source file is unchanged but the returned values, units or axes differ from the '
                f"saved result. It was saved by RIPLpy {source.get('riplpy_version', 'unknown')}; this is "
                f"RIPLpy {page['source']['riplpy_version']}.")
        verification = {'source': 'verified', 'result': 'verified' if recorded is not None else 'not_recorded'}
        if page['source']['dataset'] in ('optical.index', 'optical.references'):
            current = page['manifest'].get('references')
            verification['references'] = (
                'missing' if current is None else 'not_recorded' if compared is None
                else 'verified' if current == compared else 'changed')
            notes = page.get('warnings', [])
            if verification['references'] == 'changed':
                notes = notes + [f"{current['file']} is not the file that the saved page was checked with."]
            if verification['references'] in ('changed', 'missing'):
                notes = list(dict.fromkeys(saved_warnings + notes))
            for note in notes:
                if note not in page.get('warnings', []):
                    integrity.warn(note)
            if notes:
                page['warnings'] = notes
        return {**page, 'verification': verification}

    def compare_records(self, dataset, other_dataset, *, Z=None, A=None, nuclide=None, other=None,
                        fields=None, other_fields=None, limit=50):
        """Return two independent nuclide queries with their own provenance.

        This operation returns the original quantities and units on each side.
        It does not calculate differences or infer that the quantities match.
        """
        other = self if other is None else other
        if not isinstance(other, RiplLibrary):
            raise QueryError('invalid_query', 'The comparison must use a configured RiplLibrary.')
        if (self._spec(dataset).key != 'nuclide' or other._spec(other_dataset).key != 'nuclide'
                or (nuclide is None and (Z is None or A is None))):
            raise QueryError('invalid_query', 'Compare two nuclide datasets using a nuclide or Z and A.')
        return {
            'left': self.query(dataset, Z=Z, A=A, nuclide=nuclide, fields=fields, limit=limit),
            'right': other.query(other_dataset, Z=Z, A=A, nuclide=nuclide,
                                 fields=other_fields, limit=limit),
        }

    def iter_pages(self, dataset, **query):
        """Yield query pages and keep the selected source fixed throughout."""
        page = self.query(dataset, **query)
        source = dict(page['source'])
        while True:
            next_offset = page['next_offset']
            yield page
            if next_offset is None:
                return
            query['offset'] = next_offset
            query['expected_sha256'] = source['sha256']
            page = self.query(dataset, **query)
            if _citation_source(page['source']) != _citation_source(source):
                raise QueryError('source_changed', 'A different source was selected while paging.')

    def get_records(self, dataset, nuclides, *, fields=None, all_fits=True, limit=50,
                    energy=None, parity=None, spin=None):
        """Look up a bounded batch, keeping successes and per-nuclide errors."""
        if not isinstance(nuclides, (list, tuple)) or not 1 <= len(nuclides) <= 50:
            raise QueryError('invalid_query', 'Provide between 1 and 50 nuclides.')
        if self._spec(dataset).key not in ('nuclide', 'compound'):
            raise QueryError('invalid_query', 'This dataset does not use nuclide keys.')
        items = []
        for selector in nuclides:
            try:
                nucleus = _resolve_nuclide(selector)
            except QueryError as exc:
                try:
                    original = json.loads(json.dumps(selector, allow_nan=False))
                except (TypeError, ValueError):
                    original = str(selector)
                items.append({'nuclide': None, 'selector': original,
                              'error': {'code': exc.code, 'message': str(exc)}})
                continue
            nucleus = {'Z': nucleus.Z, 'A': nucleus.A}
            try:
                page = self.query(dataset, **nucleus, fields=fields, all_fits=all_fits, limit=limit,
                                  energy=energy, parity=parity, spin=spin)
                items.append({'nuclide': nucleus, 'result': page})
            except QueryError as exc:
                items.append({'nuclide': nucleus, 'error': {'code': exc.code, 'message': str(exc)}})
        return items


@dataclass(frozen=True)
class RiplDataset:
    """A lazy dataset view bound to one RIPL installation."""

    library: RiplLibrary
    id: str

    def describe(self):
        """Return the schema and source availability without parsing the data."""
        return self.library.describe_dataset(self.id)

    def query(self, nuclide=None, **options):
        """Return one cited result page, optionally filtered by nuclide."""
        return self.library.query(self.id, nuclide=nuclide, **options)

    def iter_pages(self, nuclide=None, **options):
        """Iterate cited pages for the selected source."""
        return self.library.iter_pages(self.id, nuclide=nuclide, **options)

    def get_records(self, nuclides, **options):
        """Look up several nuclides with an independent result for each."""
        return self.library.get_records(self.id, nuclides, **options)

    def to_dataframe(self, nuclide=None, **options):
        """Export matching rows with column units and provenance in DataFrame.attrs."""
        try:
            import pandas as pd
        except ImportError as exc:
            raise ImportError("Install 'riplpy[dataframe]' for DataFrame export.") from exc

        records = []
        citations, manifests, units = [], [], {}
        for page in self.iter_pages(nuclide, **options):
            records.extend(page['records'])
            citations.append(page['citation'])
            manifests.append(page['manifest'])
            units.update(page['units'])
        frame = pd.json_normalize(records)
        frame.attrs.update(units=units, citations=citations, manifests=manifests)
        return frame


def _describe(name, spec):
    schema = _schema(spec, name)
    releases = [release for release in ('ripl3', 'ripl4') if spec.paths(release)]
    axes = _axes(name, schema)
    return {
        'dataset': name, 'key': spec.key,
        'aliases': [alias for alias, target in _ALIASES.items() if target == name],
        'supports_nuclide_selector': spec.key in ('nuclide', 'compound'),
        'releases': releases,
        'partition_selectors': {release: _partition_selectors(spec.paths(release))
                                for release in releases},
        'supports_energy_slice': 'energy' in axes,
        'supports_spin_slice': 'spin' in axes,
        'axes': axes,
        'fields': schema,
    }


def dataset_catalog():
    """Return the static, release-aware catalog without opening an installation."""
    return {
        'schema_version': QUERY_SCHEMA_VERSION,
        'datasets': [_describe(name, _DATASETS[name]) for name in sorted(_DATASETS)],
    }
