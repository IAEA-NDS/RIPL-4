"""Reproducible isotope-chain comparisons of RIPL atomic mass excesses."""

import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__
from .collections import _plain_integer
from .elements import Elements, MAX_Z
from .exceptions import ElementNotFoundError
from .library import QueryError, RiplLibrary


BUNDLE_SCHEMA_VERSION = '1.0'
_MASS_FIELDS = {
    'masses.ame20': {'Mexp'},
    'masses.frdm1995': {'Mexp', 'Mth'},
    'masses.frdm2012': {'Mexp', 'Mth'},
}
_MASS_LABELS = {'masses.ame20': 'AME2020', 'masses.frdm1995': 'FRDM1995', 'masses.frdm2012': 'FRDM2012'}
_INPUT_ROLES = ('left', 'right', 'reference')
_ROW_FIELDS = (
    'Z', 'A', 'm', 'element',
    'left', 'left_status', 'left_uncertainty',
    'right', 'right_status', 'right_uncertainty',
    'reference', 'reference_status', 'reference_uncertainty',
    'left_minus_right', 'left_minus_reference', 'right_minus_reference',
)
_UNITS = {name: 'MeV' for name in _ROW_FIELDS[4:] if not name.endswith('_status')}
_OUTPUTS = {'README.md', 'manifest.json', 'comparison.csv', 'comparison.parquet', 'residuals.png'}

_REPRODUCED = _OUTPUTS - {'residuals.png'}


def _digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)
                  .encode('utf-8')).hexdigest()


def _file_digest(path):
    with path.open('rb') as source:
        checksum = sha256()
        for chunk in iter(lambda: source.read(1024 * 1024), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


def _write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def _parquet_schema(pa, manifest_sha256):
    return pa.schema([
        (name, pa.int64() if name in ('Z', 'A', 'm') else
         pa.string() if name == 'element' or name.endswith('_status') else pa.float64())
        for name in _ROW_FIELDS
    ], metadata={
        b'riplpy.units': json.dumps(_UNITS, sort_keys=True).encode(),
        b'riplpy.manifest.sha256': manifest_sha256.encode(),
    })


def _check_parquet(path, rows, manifest_sha256):
    """Compare every column, unit and row of the saved table with ``rows``."""
    try:
        import pyarrow as pa
        from pyarrow import parquet
    except ImportError as exc:
        raise QueryError('missing_dependency', 'Install riplpy[analysis] to verify comparison.parquet.') from exc
    try:
        table = parquet.read_table(path)
    except (OSError, pa.ArrowException) as exc:
        raise QueryError('invalid_bundle', 'Could not read comparison.parquet.') from exc
    expected = pa.Table.from_pylist(rows, schema=_parquet_schema(pa, manifest_sha256))
    if not table.equals(expected, check_metadata=True):
        raise QueryError('result_changed', 'comparison.parquet differs from the rows reconstructed from the sources.')


def _csv_bytes(rows):
    output = StringIO(newline='')
    writer = csv.DictWriter(output, fieldnames=_ROW_FIELDS)
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue().encode('utf-8')


def _element_number(element):
    try:
        Z = Elements.element(element.strip()) if isinstance(element, str) else _plain_integer(element)
    except ElementNotFoundError as exc:
        raise QueryError('invalid_query', f'Unknown element {element!r}.') from exc
    if type(Z) is not int or not 1 <= Z <= MAX_Z:
        raise QueryError('invalid_query', f'Specify an element symbol, name, or proton number from 1 to {MAX_Z}.')
    return Z


def _input_spec(library, dataset, field):
    if (not isinstance(library, RiplLibrary) or not isinstance(dataset, str)
            or not isinstance(field, str) or field not in _MASS_FIELDS.get(dataset, set())):
        raise QueryError('incompatible_quantity',
                         'Select an AME20, FRDM1995, or FRDM2012 atomic mass-excess field.')
    metadata = library.describe_dataset(dataset)['fields']
    if metadata.get(field, {}).get('unit') != 'MeV':
        raise QueryError('incompatible_quantity', f'{dataset}.{field} is not atomic mass excess in MeV.')
    projection = [field]
    if field == 'Mexp':
        projection += [name for name in ('flag', 'Err') if name in metadata]
    return {'release': library.release, 'dataset': dataset, 'field': field, 'fields': projection}


def _value(record, field):
    value = record.get(field)
    if value is not None and (type(value) not in (int, float) or not isfinite(value)):
        raise QueryError('invalid_source_value', f'Invalid numerical value in {field}.')
    return value


def _collect_input(library, spec, Z, saved_pages=None):
    if saved_pages is None:
        pages = library.iter_pages(spec['dataset'], Z=Z, fields=spec['fields'], limit=50)
    else:
        if not isinstance(saved_pages, list) or not saved_pages:
            raise QueryError('invalid_bundle', 'The input has no replay pages.')
        pages = (library.replay(page['manifest']) for page in saved_pages)
    trace, records = [], {}
    next_offset = 0
    for page in pages:
        query = page['manifest']['query']
        if next_offset is None or any(query.get(key) != value for key, value in {
            'dataset': spec['dataset'], 'fields': spec['fields'], 'Z': Z, 'A': None,
            'identifier': None, 'limit': 50, 'offset': next_offset, 'all_fits': True,
            'energy': None, 'parity': None, 'spin': None,
        }.items()):
            raise QueryError('invalid_bundle', 'The replay pages do not cover the declared isotope-chain query.')
        next_offset = page['next_offset']
        locator = page['citation']['locator']['records']
        for record, cited in zip(page['records'], locator, strict=True):
            key = cited['key']
            identity = (key['Z'], key['A'], key.get('m', 0))
            if identity in records:
                raise QueryError('ambiguous_record', f'{spec["dataset"]} has multiple rows for {identity}.')
            value = _value(record, spec['field'])
            if spec['field'] == 'Mexp' and record.get('flag') == 0:
                value = None
            uncertainty = _value(record, 'Err') if value is not None and spec['field'] == 'Mexp' else None
            if uncertainty is not None and uncertainty < 0:
                raise QueryError('invalid_source_value', 'A reported mass uncertainty is negative.')
            status = 'unreported' if value is None else 'available'
            if value is not None and spec['field'] == 'Mexp':
                status = {1: 'recommended', 2: 'measured'}.get(record.get('flag'), 'unknown_quality')
            records[identity] = (value, status, uncertainty)
        trace.append({'manifest': page['manifest'], 'records_sha256': _digest(page['records'])})
    if not trace or next_offset is not None:
        raise QueryError('invalid_bundle', 'The input is missing query pages.')
    return records, trace


def _scientific_trace(trace, saved):
    """Drop what may differ between RIPLpy versions that return the same numbers.

    These are the version itself, the warnings, which depend on the published files
    that the version knows, and, when ``saved`` predates it, the result checksum. The records, queries, source checksums and citations remain.
    """
    result = []
    for page, reference in zip(trace, saved, strict=True):
        manifest = {name: value for name, value in page['manifest'].items()
                    if name not in ('reader', 'references', 'warnings') and (name != 'result' or name in reference['manifest'])}
        manifest['source'] = {name: value for name, value in manifest['source'].items() if name != 'riplpy_version'}
        result.append({**page, 'manifest': manifest})
    return result


def _subtract(left, right):
    return None if left is None or right is None else left - right


def _combine(records, symbol):
    rows = []
    for Z, A, m in sorted(set().union(*(data.keys() for data in records.values()))):
        row = {'Z': Z, 'A': A, 'm': m, 'element': symbol}
        for role in _INPUT_ROLES:
            value, status, uncertainty = records.get(role, {}).get(
                (Z, A, m), (None, 'missing' if role in records else 'not_selected', None))
            row.update({role: value, f'{role}_status': status, f'{role}_uncertainty': uncertainty})
        row.update({
            'left_minus_right': _subtract(row['left'], row['right']),
            'left_minus_reference': _subtract(row['left'], row['reference']),
            'right_minus_reference': _subtract(row['right'], row['reference']),
        })
        rows.append(row)
    return rows


@dataclass
class AnalysisResult:
    """A cited comparison and the query inputs needed to verify it."""

    recipe: dict
    inputs: dict
    rows: list

    @property
    def warnings(self):
        """Warnings of the source pages, for example about a damaged file."""
        return list(dict.fromkeys(note for trace in self.inputs.values() for page in trace
                                  for note in page['manifest'].get('warnings', [])))

    @property
    def summary(self):
        return {
            'rows': len(self.rows),
            'paired_models_or_tables': sum(row['left_minus_right'] is not None for row in self.rows),
            'measured_reference': sum(row['reference_status'] == 'measured' for row in self.rows),
            'recommended_reference': sum(row['reference_status'] == 'recommended' for row in self.rows),
        }

    def as_dict(self):
        """Return a JSON-compatible result with citations and versioned recipe."""
        return {'recipe': self.recipe, 'inputs': self.inputs, 'rows': self.rows, 'units': dict(_UNITS),
                'summary': self.summary, **({'warnings': self.warnings} if self.warnings else {})}

    def write_bundle(self, directory, *, ro_crate=False):
        """Write a new bundle of data, citations, and a residual figure."""
        try:
            import pyarrow as pa
            from pyarrow import parquet
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from matplotlib.figure import Figure
        except ImportError as exc:
            raise QueryError('missing_dependency', 'Install riplpy[analysis] to write an analysis bundle.') from exc

        output = Path(directory).expanduser()
        if output.exists():
            raise QueryError('output_exists', f'Bundle output already exists at {output}.')
        if not self.rows:
            raise QueryError('record_not_found', 'No isotope rows are available for this comparison.')
        manifest = {key: value for key, value in self.as_dict().items() if key != 'rows'}
        manifest.update({'schema_version': BUNDLE_SCHEMA_VERSION, 'reader_version': __version__,
                         'recipe_sha256': _digest(self.recipe), 'rows_sha256': _digest(self.rows)})
        try:
            output.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(prefix='.riplpy-bundle-', dir=output.parent) as staging:
                staged = Path(staging) / 'bundle'
                staged.mkdir()
                _write_json(staged / 'manifest.json', manifest)
                (staged / 'comparison.csv').write_bytes(_csv_bytes(self.rows))
                schema = _parquet_schema(pa, _file_digest(staged / 'manifest.json'))
                parquet.write_table(pa.Table.from_pylist(self.rows, schema=schema), staged / 'comparison.parquet')
                figure = Figure(figsize=(8.8, 4.2), layout='constrained')
                FigureCanvasAgg(figure)
                axes = figure.add_subplot()
                axes.axhline(0, linewidth=0.8, color='#6b7280')
                labels = {
                    role: f"{_MASS_LABELS[spec['dataset']]} {spec['field']}"
                    for role, spec in self.recipe['inputs'].items()
                }
                if len(set(labels.values())) != len(labels):
                    labels = {role: f'{role.capitalize()} {label}' for role, label in labels.items()}
                has_points = False
                for left, right, marker, color in (
                    ('left', 'right', 'o', '#0072B2'),
                    ('left', 'reference', '^', '#A23B00'),
                    ('right', 'reference', 's', '#007A56'),
                ):
                    name = f'{left}_minus_{right}'
                    pairs = [(row['A'], row[name]) for row in self.rows if row[name] is not None]
                    if pairs:
                        axes.scatter(*zip(*pairs), label=f'{labels[left]} − {labels[right]}',
                                     marker=marker, color=color, s=22)
                        has_points = True
                axes.set(xlabel='Mass number A', ylabel='Mass-excess difference (MeV)',
                         title=f"{self.recipe['element']} isotope chain")
                if has_points:
                    axes.legend(frameon=False, loc='upper left', bbox_to_anchor=(1.01, 1))
                else:
                    axes.text(0.5, 0.5, 'No overlapping values', transform=axes.transAxes, ha='center')
                figure.savefig(staged / 'residuals.png', dpi=180)
                (staged / 'README.md').write_text(self._readme(), encoding='utf-8')
                artifacts = set(_OUTPUTS)
                if ro_crate:
                    _write_json(staged / 'ro-crate-metadata.json', _ro_crate(artifacts))
                    artifacts.add('ro-crate-metadata.json')
                _write_json(staged / 'bundle.json', {
                    'schema_version': BUNDLE_SCHEMA_VERSION,
                    'artifacts': {name: _file_digest(staged / name) for name in sorted(artifacts)},
                })
                if output.exists():
                    raise QueryError('output_exists', f'Bundle output already exists at {output}.')
                staged.rename(output)
        except OSError as exc:
            raise QueryError('output_unwritable', f'Could not write analysis bundle to {output}.') from exc
        return output

    def _readme(self):
        sources = '\n'.join(
            f"- {role.capitalize()} uses {spec['release']} `{spec['dataset']}.{spec['field']}`."
            for role, spec in self.recipe['inputs'].items()
        )
        return (
            f"# {self.recipe['element']} isotope-chain mass comparison\n\n"
            f"The table contains {self.summary['rows']} rows and "
            f"{self.summary['paired_models_or_tables']} paired left and right values.\n\n"
            f"{sources}\n\n"
            + ''.join(f'**Warning:** {note}\n\n' for note in self.warnings) +
            "All mass excesses, residuals, and reported uncertainties are in MeV. Differences "
            "subtract the second named column from the first. Blank values indicate missing "
            "or unreported data. Each status column records the source availability and, for "
            "AME20, whether its value was measured or recommended. The uncertainty columns "
            "carry source evaluation uncertainties where reported. The model differences "
            "describe model spread.\n\n"
            "Open the CSV or Parquet file to inspect results offline. Use `manifest.json` for "
            "the query recipes, source citations, and logical row digest. Run "
            "`riplpy bundle verify DIRECTORY --source RELEASE=PATH` with your own source "
            "installations to reproduce the table.\n"
        )


def compare_chain(library, left_dataset, right_dataset, *, element, other_library=None,
                  left_field='Mth', right_field='Mth', reference_dataset=None,
                  reference_library=None, reference_field='Mexp'):
    """Outer-join one isotope chain using compatible atomic mass-excess fields."""
    Z = _element_number(element)
    libraries = {'left': library, 'right': library if other_library is None else other_library}
    selections = {'left': (left_dataset, left_field), 'right': (right_dataset, right_field)}
    if reference_dataset is not None:
        libraries['reference'] = library if reference_library is None else reference_library
        selections['reference'] = (reference_dataset, reference_field)
    elif reference_library is not None:
        raise QueryError('invalid_query', 'Choose a reference dataset when supplying its library.')
    specs = {role: _input_spec(libraries[role], *selection) for role, selection in selections.items()}
    recipe = {
        'operation': 'compare_mass_chain', 'Z': Z, 'element': Elements.symbol(Z),
        'quantity': 'atomic_mass_excess', 'unit': 'MeV', 'join': {'type': 'outer', 'keys': ['Z', 'A', 'm']},
        'inputs': specs,
    }
    records, traces = {}, {}
    for role, spec in specs.items():
        records[role], traces[role] = _collect_input(libraries[role], spec, Z)
    result = AnalysisResult(recipe, traces, _combine(records, recipe['element']))
    if not result.rows:
        raise QueryError('record_not_found', f"No records for {recipe['element']} in the selected mass tables.")
    return result


class AnalysisBundle:
    """Inspect and verify a bundle without using executable bundled content."""

    def __init__(self, directory):
        self.path = Path(directory).expanduser()

    def _load_json(self, name):
        path = self.path / name
        if path.is_symlink():
            raise QueryError('invalid_bundle', f'Expected a regular bundle file for {name}.')
        try:
            value = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError) as exc:
            raise QueryError('invalid_bundle', f'Could not read {name}.') from exc
        if not isinstance(value, dict) or value.get('schema_version') != BUNDLE_SCHEMA_VERSION:
            raise QueryError('invalid_bundle', f'Unsupported schema in {name}.')
        return value

    def verify(self, sources):
        """Rebuild the comparison from the sources and check the saved files against it.

        Supply RiplLibrary objects or paths keyed by release or input role.

        The manifest, both tables and the summary are compared with the
        reconstruction; the result lists them under ``reproduced``. The figure
        and the optional RO-Crate file can only be compared with the checksums
        in ``bundle.json`` and are listed under ``checksum_only``. Reading the
        Parquet table needs ``riplpy[analysis]``.

        A bundle written by another RIPLpy version passes when this version
        gives the same numbers, units and citations from the same source files.
        The wording of its README.md may differ between versions, in which case
        that file is listed under ``checksum_only``.
        """
        index = self._load_json('bundle.json').get('artifacts')
        if not isinstance(index, dict) or set(index) not in (_OUTPUTS, _OUTPUTS | {'ro-crate-metadata.json'}):
            raise QueryError('invalid_bundle', 'The bundle index does not list the required artifacts.')
        for name, digest in index.items():
            path = self.path / name
            if path.is_symlink():
                raise QueryError('invalid_bundle', f'Expected a regular bundle file for {name}.')
            try:
                actual = _file_digest(path)
            except OSError as exc:
                raise QueryError('invalid_bundle', f'Could not read artifact {name}.') from exc
            if actual != digest:
                raise QueryError('artifact_changed', f'Artifact {name} does not match its checksum.')
        manifest = self._load_json('manifest.json')
        return self._verify_contents(manifest, sources, index)

    def _verify_contents(self, manifest, sources, artifacts):
        version = manifest.get('reader_version')
        versions = f'It was saved by RIPLpy {version}; this is RIPLpy {__version__}.'
        reproduced = set(_REPRODUCED)
        try:
            recipe, traces = manifest['recipe'], manifest['inputs']
            specs = recipe['inputs']
            Z = recipe['Z']
            if (recipe['operation'] != 'compare_mass_chain' or _digest(recipe) != manifest['recipe_sha256']
                    or set(specs) not in ({'left', 'right'}, set(_INPUT_ROLES)) or traces.keys() != specs.keys()
                    or recipe['quantity'] != 'atomic_mass_excess' or recipe['unit'] != 'MeV'
                    or recipe['join'] != {'type': 'outer', 'keys': ['Z', 'A', 'm']}
                    or recipe['element'] != Elements.symbol(_element_number(Z))):
                raise QueryError('invalid_bundle', 'Invalid mass comparison recipe.')
            records = {}
            for role, spec in specs.items():
                release = spec['release']
                source = sources.get(role, sources.get(release))
                if source is None:
                    raise QueryError('missing_source', f'Provide a source installation for {role} ({release}).')
                library = source if isinstance(source, RiplLibrary) else RiplLibrary.open(source, version=release)
                if library.release != release:
                    raise QueryError('source_changed', f'The {role} source must be {release}.')
                if spec != _input_spec(library, spec['dataset'], spec['field']):
                    raise QueryError('invalid_bundle', f'Invalid metadata for the {role} input.')
                records[role], actual = _collect_input(library, spec, Z, traces[role])
                if _scientific_trace(actual, traces[role]) != _scientific_trace(traces[role], traces[role]):
                    raise QueryError('result_changed',
                                     f'The replayed {role} input differs from the saved result. {versions}')
            rows = _combine(records, recipe['element'])
            if (_digest(rows) != manifest['rows_sha256']
                    or sha256(_csv_bytes(rows)).hexdigest() != artifacts['comparison.csv']):
                raise QueryError('result_changed', f'The reconstructed rows differ from the saved result. {versions}')
            result = AnalysisResult(recipe, traces, rows)
            if any(manifest.get(name) != value for name, value in result.as_dict().items() if name != 'rows'):
                raise QueryError('result_changed', 'The manifest summary or units differ from the saved result.')
            _check_parquet(self.path / 'comparison.parquet', rows, artifacts['manifest.json'])
            if (self.path / 'README.md').read_text(encoding='utf-8') != result._readme():
                if version == __version__:
                    raise QueryError('result_changed', 'README.md differs from the summary of the reconstructed rows.')
                reproduced.remove('README.md')
        except (AttributeError, KeyError, TypeError, ValueError) as exc:
            raise QueryError('invalid_bundle', 'The bundle manifest has invalid fields.') from exc
        return {'verified_artifacts': len(artifacts), 'verified_rows': len(rows),
                'rows_sha256': manifest['rows_sha256'], 'reader_version': version,
                'reproduced': sorted(reproduced), 'checksum_only': sorted(set(artifacts) - reproduced)}


def _ro_crate(artifacts):
    """Describe the executed comparison for Process Run RO-Crate consumers."""
    profile = 'https://w3id.org/ro/wfrun/process/0.6'
    tool = 'https://github.com/mrmumpow/riplpy'
    return {
        '@context': ['https://w3id.org/ro/crate/1.3/context', 'https://w3id.org/ro/terms/workflow-run/context'],
        '@graph': [
            {'@id': 'ro-crate-metadata.json', '@type': 'CreativeWork', 'about': {'@id': './'},
             'conformsTo': {'@id': 'https://w3id.org/ro/crate/1.3'}},
            {'@id': './', '@type': 'Dataset', 'name': 'RIPLpy isotope-chain mass comparison',
             'description': 'A reproducible comparison of evaluated or calculated atomic mass excesses.',
             'conformsTo': {'@id': profile}, 'hasPart': [{'@id': name} for name in sorted(artifacts)],
             'mentions': [{'@id': '#comparison'}, {'@id': tool}]},
            {'@id': profile, '@type': 'CreativeWork', 'name': 'Process Run Crate', 'version': '0.6'},
            {'@id': tool, '@type': 'SoftwareApplication', 'name': 'RIPLpy', 'softwareVersion': __version__},
            {'@id': '#comparison', '@type': 'CreateAction', 'name': 'RIPLpy isotope-chain comparison',
             'endTime': datetime.now(timezone.utc).isoformat(),
             'instrument': {'@id': tool}, 'object': {'@id': 'manifest.json'},
             'result': [{'@id': name} for name in ('comparison.csv', 'comparison.parquet', 'residuals.png')]},
            *[{'@id': name, '@type': 'File'} for name in sorted(artifacts)],
        ],
    }
