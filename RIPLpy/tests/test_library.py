"""Regression tests for release-scoped queries and their agent interfaces."""

import hashlib
import json
from contextlib import nullcontext
from pathlib import Path
import sys

import pytest

from riplpy import Nuclide, QueryError, RiplLibrary, ZNTuple, config
from riplpy import library as library_module
from tests.checksums import accept


@pytest.fixture
def libraries(tmp_path):
    old = tmp_path / 'old'
    new = tmp_path / 'new'
    for root in (old, new):
        (root / 'resonances').mkdir(parents=True)
    (old / 'resonances/resonances0.dat').write_text(
        ' 13 Al  27  2.5   7.725  5.50E+01  6.00E+00   2.30  1.30  1600  400  07I\n'
    )
    (new / 'resonances/resonances_L0.dat').touch()
    accept(tmp_path)
    return RiplLibrary.open(old), RiplLibrary.open(new)


def test_library_discovery_is_independent_of_global_release(libraries, monkeypatch):
    old, new = libraries
    monkeypatch.setattr(config, '_ripl_version_override', 'ripl4')
    assert old.release == 'ripl3'
    assert new.release == 'ripl4'
    assert old.describe_dataset('masses.ame20')['status'] == 'not_in_release'
    info = new.describe_dataset('masses.ame20')
    assert info['status'] == 'missing_file'
    assert info['fields']['Mexp']['unit'] == 'MeV'
    assert new.describe_dataset('resonances.swave')['status'] == 'available'
    assert config.get_version() == 'ripl4'


def test_default_library_path_and_ambiguous_layout(libraries, monkeypatch):
    old, _ = libraries
    monkeypatch.setattr(config, '_ripl_path_override', None)
    monkeypatch.setenv('RIPL_LOCATION', str(old.path))
    assert RiplLibrary.open() == old

    (old.path / 'resonances/resonances_L0.dat').touch()
    with pytest.raises(QueryError) as failure:
        RiplLibrary.open()
    assert failure.value.code == 'ambiguous_release'
    assert RiplLibrary.open(version='ripl3') == old
    assert RiplLibrary.open(version='ripl4').release == 'ripl4'


def test_lazy_dataset_view_uses_canonical_ids_and_cited_exports(libraries):
    old, _ = libraries
    dataset = old.dataset('masses.frdm95')
    assert dataset.id == 'masses.frdm1995'
    assert dataset.describe()['aliases'] == ['masses.frdm95']
    assert dataset.describe()['status'] == 'missing_file'

    dataset = old.dataset('resonances.swave')
    page = dataset.query('Al-27', fields=['D'])
    assert list(dataset.iter_pages('Al-27', fields=['D'])) == [page]
    assert dataset.get_records(['Al-27'], fields=['D'])[0]['result'] == page
    pytest.importorskip('pandas')
    frame = dataset.to_dataframe('Al-27', fields=['D'])
    assert frame.loc[0, 'n.A'] == 27
    assert frame.attrs['units']['D'] == 'eV'
    assert frame.attrs['citations'] == [page['citation']]
    assert frame.attrs['manifests'] == [page['manifest']]


def test_library_query_preserves_fields_provenance_and_lookup_failures(libraries):
    old, new = libraries
    page = old.query('resonances.swave', Z=13, A=27, fields=['D', 'Str'])
    assert page['records'][0]['D'] == pytest.approx(55_000)
    assert page['records'][0]['Str'] == pytest.approx(2.3)
    assert page['records'][0]['n']['A'] == 27
    assert page['units']['D'] == 'eV'
    source = page['source']
    assert source['release'] == 'ripl3'
    assert source['file'] == 'resonances/resonances0.dat'
    assert source['sha256'] == hashlib.sha256((old.path / source['file']).read_bytes()).hexdigest()
    assert page['citation'] == {
        'schema_version': '1.0', 'library': 'ripl', 'release': 'ripl3',
        'source': {'dataset': 'resonances.swave', 'model': 'swave', 'file': source['file']},
        'checksum': {'algorithm': 'sha256', 'digest': source['sha256'], 'scope': 'file'},
        'locator': {'kind': 'nuclide', 'records': [{'key': {'Z': 13, 'A': 27}}]},
    }
    assert page['manifest']['citation'] == page['citation']
    assert page['manifest']['citation'] is not page['citation']
    assert page['manifest']['operation'] == 'query_records'
    assert page['manifest']['reader'] == {'name': 'riplpy', 'version': source['riplpy_version']}
    assert not new.query('resonances.swave')['records']
    assert old.query('resonances.swave', Z=13, A=27)['records'][0]['Str'] == 2.3
    for lib, dataset, code in (
        (old, 'resonances.swave', 'record_not_found'),
        (old, 'masses.ame20', 'not_in_release'),
        (new, 'masses.ame20', 'missing_file'),
    ):
        with pytest.raises(QueryError) as failure:
            lib.query(dataset, Z=13, A=28)
        assert failure.value.code == code


REPLAYED = {'source': 'verified', 'result': 'verified'}


@pytest.mark.parametrize('offset', [10**6, sys.maxsize, 10**30])
def test_offset_beyond_the_last_record_gives_an_empty_page(libraries, offset):
    old, _ = libraries
    page = old.query('resonances.swave', offset=offset)
    assert page['records'] == [] and page['next_offset'] is None


def test_replay_accepts_legacy_manifests_and_relocated_installations(libraries, tmp_path):
    old, _ = libraries
    page = old.query('resonances.swave', nuclide='Al-27')
    manifest = json.loads(json.dumps(page['manifest']))
    manifest['reader']['version'] = '0.9'
    manifest['source']['riplpy_version'] = '0.9'
    assert manifest['query']['Z'] == 13 and manifest['query']['A'] == 27
    assert 'nuclide' not in manifest['query']

    root = tmp_path / 'copy'
    relative = page['source']['file']
    copied_file = root / relative
    copied_file.parent.mkdir(parents=True)
    copied_file.write_bytes((old.path / relative).read_bytes())
    accept(root)
    relocated = RiplLibrary.open(root)
    assert relocated.replay(manifest) == {**page, 'verification': REPLAYED}

    # A manifest saved before result checksums existed proves only the source.
    legacy = {name: manifest[name] for name in ('schema_version', 'source', 'query')}
    assert relocated.replay(legacy) == {
        **page, 'verification': {'source': 'verified', 'result': 'not_recorded'}}


def test_replay_reports_values_that_a_different_reader_changes(libraries, monkeypatch):
    """Unchanged source bytes do not guarantee unchanged numbers: a later
    reader can cut the columns differently or report another unit."""
    from riplpy.resonances import swave

    old, _ = libraries
    manifest = old.query('resonances.swave', nuclide='Al-27')['manifest']
    load = swave.Database.load

    def other_reader(self, path):
        load(self, path)
        for entry in self.data.values():
            entry.D = entry.D / 1000

    library_module._load_file.cache_clear()
    with monkeypatch.context() as patch:
        patch.setattr(swave.Database, 'load', other_reader)
        with pytest.raises(QueryError, match='returned values') as failure:
            old.replay(manifest)
    library_module._load_file.cache_clear()
    assert failure.value.code == 'result_changed'
    assert old.replay(manifest)['verification'] == REPLAYED


@pytest.mark.parametrize('result', [None, {}, {'algorithm': 'sha256', 'digest': 'x'}, 'abc'])
def test_replay_rejects_an_unusable_result_checksum(libraries, result):
    old, _ = libraries
    manifest = old.query('resonances.swave', nuclide='Al-27')['manifest']
    manifest['result'] = result
    with pytest.raises(QueryError) as failure:
        old.replay(manifest)
    assert failure.value.code == 'invalid_manifest'


def test_replay_detects_changed_file_before_reader_errors(libraries, monkeypatch):
    from riplpy.resonances import swave

    old, _ = libraries
    page = old.query('resonances.swave', nuclide='Al-27')
    path = old.path / page['source']['file']
    path.write_bytes(path.read_bytes() + b'\n')

    def unreadable(self, path):
        raise Exception('legacy parser error')

    monkeypatch.setattr(swave.Database, 'load', unreadable)
    with pytest.raises(QueryError) as failure:
        old.replay(page['manifest'])
    assert failure.value.code == 'source_changed'
    with pytest.raises(QueryError) as failure:
        old.query('resonances.swave', nuclide='Al-27')
    assert failure.value.code == 'source_unreadable'


@pytest.mark.parametrize('change', [
    lambda manifest: manifest.pop('reader'),
    lambda manifest: manifest.update(operation='compare_records'),
    lambda manifest: manifest['citation']['checksum'].update(scope='archive_member'),
    lambda manifest: manifest['citation']['locator']['records'][0]['key'].update(A=28),
])
def test_replay_rejects_inconsistent_manifest_metadata(libraries, change):
    old, _ = libraries
    page = old.query('resonances.swave', Z=13, A=27)
    manifest = page['manifest']
    change(manifest)
    with pytest.raises(QueryError, match='Manifest') as failure:
        old.replay(manifest)
    assert failure.value.code == 'invalid_manifest'


@pytest.mark.parametrize('selector', [
    '27Al', '27-Al', 'Al-27', 'aluminum-27', 13027, '13027',
    (13, 27), ('Al', 27), ZNTuple(13, 14),
    {'Z': 13, 'N': 14}, {'sym': 'Al', 'N': 14},
    Nuclide.parse(('Al', 14), count='N'),
    Nuclide.parse((13, 14), count='N'),
])
def test_nuclide_selectors_share_canonical_query(libraries, selector):
    old, _ = libraries
    dataset = 'resonances.swave'
    expected = old.query(dataset, Z=13, A=27)
    assert old.query(dataset, nuclide=selector) == expected
    assert old.replay(expected['manifest']) == {**expected, 'verification': REPLAYED}
    assert old.get_records(dataset, [selector]) == [
        {'nuclide': {'Z': 13, 'A': 27}, 'result': expected},
    ]
    assert old.compare_records(dataset, dataset, nuclide=selector) == {
        'left': expected, 'right': expected,
    }


@pytest.mark.parametrize('args', [
    {'nuclide': (-1, 27)}, {'nuclide': '27/Al'},
    {'nuclide': {'sym': 'Al', 'N': -1}}, {'nuclide': {'sym': 'unknown', 'N': 1}},
    {'nuclide': {'Z': 13, 'A': 27, 'N': 14}}, {'nuclide': '27Al', 'Z': 13},
    {'nuclide': '27Alm'}, {'nuclide': True},
])
def test_invalid_nuclide_selector(libraries, args):
    old, _ = libraries
    with pytest.raises(QueryError) as failure:
        old.query('resonances.swave', **args)
    assert failure.value.code == 'invalid_query'


def test_batch_isolates_malformed_and_absent_nuclides(libraries):
    old, _ = libraries
    records = old.get_records('resonances.swave', ['Al-27', ['Ge', '68'], 'Al-28', '27Al'])
    assert records[0]['result'] == records[3]['result']
    assert records[1]['nuclide'] is None
    assert records[1]['selector'] == ['Ge', '68']
    assert records[1]['error']['code'] == 'invalid_query'
    assert records[2]['error']['code'] == 'record_not_found'


def test_compound_query_accepts_nuclide_selector(libraries):
    _, library = libraries
    path = library.path / config.DATA_FILES['om_deformations']
    path.parent.mkdir(parents=True)
    path.write_text(f'{26:4d}{56:4d} Fe {0.0:10.6f} {0.0:4.1f}{1:3d}{2:2d} {0.25:10.6f}  tested\n')
    dataset = library.dataset('optical.deformations')
    assert dataset.describe()['supports_nuclide_selector']
    page = dataset.query('56Fe')
    assert page['records'][0]['key'] == [26, 56, 0.0, 2]
    assert library.replay(page['manifest']) == {**page, 'verification': REPLAYED}
    assert dataset.get_records(['Fe-56'])[0]['result'] == page


def test_lazy_hfb_query_reads_only_requested_file(libraries):
    old, _ = libraries
    folder = old.path / 'densities/level-densities-hfb'
    folder.mkdir(parents=True)
    row = '   0.25  0.112  6.00E+00 4.93E+01 6.69E+02 0.00E+00\n'
    (folder / 'z008.tab').write_text(
        '*  Z=  8 A= 16: Positive-Parity Spin-dependent Level Density *\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=0\n'
        + row + row.replace('0.25', '0.50')
    )
    (folder / 'z009.tab').write_text('deliberately unreadable')
    page = old.query('densities.hfb', Z=8, A=16, energy=[.3, .6], parity='positive')
    entry = page['records'][0]
    assert entry['positive_parity']['U'] == [.5]
    assert 'negative_parity' not in entry
    assert page['source']['file'].endswith('z008.tab')
    assert page['units']['positive_parity.rho_J'] == 'MeV^-1'
    assert 'negative_parity.rho_J' not in page['units']
    assert page['axes']['energy'] == {
        'quantity': 'excitation_energy', 'unit': 'MeV', 'fields': ['positive_parity.U'],
    }
    description = old.describe_dataset('densities.hfb')
    assert description['required_selectors'] == ['Z']
    assert description['fields']['positive_parity']['fields']['rho_J']['unit'] == 'MeV^-1'
    batch = old.get_records('densities.hfb', ['16O'], energy=[.3, .6], parity='positive', spin='0')
    assert batch[0]['result']['records'][0]['positive_parity']['U'] == [.5]
    assert batch[0]['result']['records'][0]['positive_parity']['spin_labels'] == ['0']


def test_discrete_level_queries_return_canonical_json(libraries, monkeypatch):
    from riplpy.levels import core, discrete

    _, library = libraries
    nucleus = Nuclide(Z=26, A=56)
    path = library.path / 'levels/z026.dat'
    path.parent.mkdir()
    path.touch()

    def load_level(db, filename):
        db.data[nucleus] = discrete.LevelEntry(
            nucleus, [core.DiscreteLevelInfo(energy=1, halflife=2)],
            {2: [core.DiscreteGamma(energy=1)]}, [],
        )

    monkeypatch.setattr(discrete.Database, 'load', load_level)
    page = library.query('levels.discrete_levels', nuclide='56Fe')
    assert json.loads(json.dumps(page)) == page
    assert page['records'][0]['gammas']['2'][0]['energy'] == 1
    assert page['units']['gammas.energy'] == 'MeV'
    assert page['units']['levels.halflife'] == 's'
    projected = library.query('levels.discrete_levels', nuclide='56Fe', fields=['n'])
    assert projected['records'] == [{'n': page['records'][0]['nucleus']}]


def test_coupled_channel_isotopes_can_be_discovered_and_selected(ripl_path):
    potentials = RiplLibrary.open(ripl_path).dataset('optical.potentials')
    fields = potentials.describe()['fields']['isotopes']['fields']
    assert {'Z', 'A', 'levels', 'deformations'} <= fields.keys()
    assert fields['deformations']['unit'] is None
    full = potentials.query(identifier=1)['records'][0]
    projected = potentials.query(identifier=1, fields=['isotopes'])
    assert projected['records'] == [{'key': 1, 'isotopes': full['isotopes']}]


def test_spectral_projections_retain_axes_and_report_empty_slices(libraries):
    _, library = libraries
    file = library.path / 'gamma/d1m/z026_e1'
    file.parent.mkdir(parents=True)
    file.write_text(' Z= 26 A= 56\n E[MeV] U=000MeV U=002MeV\n 1.0 2.0E-8 3.0E-8\n')
    dataset = library.dataset('gamma.d1m_e1')
    assert 'fM1' not in dataset.describe()['fields']
    assert library.describe_dataset('gamma.smlo_e1')['required_selectors'] == ['Z', 'A']
    full = dataset.query('56Fe')
    assert 'fM1' not in full['units']
    page = dataset.query('56Fe', fields=['fE1_T'])
    assert page['records'][0]['U'] == [1.0]
    assert page['records'][0]['T'] == ['U=000MeV', 'U=002MeV']
    assert page['units']['U'] == 'MeV'
    assert page['axes']['energy']['quantity'] == 'photon_energy'
    empty = dataset.query('56Fe', fields=['fE1'], energy=[1.5, 2])
    assert empty['status'] == empty['records'][0]['slice_status'] == 'empty_slice'
    assert empty['records'][0]['U'] == []


def test_compact_slo_query_keeps_duplicates_and_detects_source_changes(tmp_path):
    directory = tmp_path / 'gamma'
    directory.mkdir()
    source = directory / 'gdr-parameters&errors-exp-SLO.dat'
    source.write_text(
        '# Z A El Reac E1 CS1 W1 E2 CS2 W2 E_{min}-E_{max} Ref\n'
        ' 6 12 C 0 22.79 15.7 3.62 13.0 - 25.0 63Bur\n'
        '          0.07 0.7 0.28\n'
        ' 6 12 C 2 22.64 19.9 3.39 20.1 - 25.0 03Var\n'
        '          0.09 0.8 0.42\n'
    )
    library = RiplLibrary.open(tmp_path)
    dataset = 'gamma.experiment_slo_errors'
    first = library.query(dataset, Z=6, A=12, limit=1)
    digest = first['source']['sha256']
    assert first['next_offset'] == 1
    second = library.query(dataset, Z=6, A=12, offset=1, expected_sha256=digest)
    assert second['records'][0]['reference'] == '03Var'
    assert second['records'][0]['dCSp1'] == .8
    assert second['next_offset'] is None
    assert first['citation']['locator']['records'] == [{'key': {'Z': 6, 'A': 12}, 'occurrence': 0}]
    assert second['citation']['locator']['records'] == [{'key': {'Z': 6, 'A': 12}, 'occurrence': 1}]
    primary = library.query(dataset, Z=6, A=12, all_fits=False)
    assert primary['citation']['locator'] == first['citation']['locator']
    assert library.replay(second['manifest']) == {**second, 'verification': REPLAYED}
    source.write_text(source.read_text().replace('19.9', '20.0'))
    with pytest.raises(QueryError) as failure:
        library.query(dataset, Z=6, A=12, expected_sha256=digest)
    assert failure.value.code == 'source_changed'
    with pytest.raises(QueryError) as failure:
        library.replay(second['manifest'])
    assert failure.value.code == 'source_changed'


def test_archive_query_matches_loose_member_and_reports_checksum(libraries):
    from zipfile import ZipFile

    _, library = libraries
    archive = library.path / 'gamma/d1m.zip'
    archive.parent.mkdir()
    member = 'd1m/z026_m1'
    payload = b' Z= 26 A= 56\n U[MeV] T=0\n 1.0 2.0E-8\n 2.0 3.0E-8\n'
    with ZipFile(archive, 'w') as bundle:
        bundle.writestr(member, payload)
        bundle.writestr('../unrelated', b'not extracted')
    accept(archive.parent)
    assert library.describe_dataset('gamma.d1m_m1')['status'] == 'available'
    page = library.query('gamma.d1m_m1', Z=26, A=56, energy=(1.5, 2.5))
    assert page['records'][0]['U'] == [2.0]
    assert page['records'][0]['fM1'] == [3e-8]
    assert page['source']['member'] == member
    assert page['source']['sha256'] == hashlib.sha256(payload).hexdigest()
    assert page['citation']['source']['member'] == member
    assert page['citation']['checksum'] == {
        'algorithm': 'sha256', 'digest': hashlib.sha256(payload).hexdigest(), 'scope': 'archive_member',
    }
    with ZipFile(archive, 'w') as bundle:
        bundle.writestr(member, payload)
        bundle.writestr('elsewhere', b'different archive bytes')
    accept(archive.parent)
    assert library.replay(page['manifest']) == {**page, 'verification': REPLAYED}
    with ZipFile(archive, 'w') as bundle:
        bundle.writestr(member, b'unreadable replacement')
    with pytest.raises(QueryError) as failure:
        library.replay(page['manifest'])
    assert failure.value.code == 'source_changed'

    loose_file = archive.parent / member
    loose_file.parent.mkdir()
    loose_file.write_bytes(payload)
    assert library.query('gamma.d1m_m1', Z=26, A=56)['citation']['checksum']['scope'] == 'file'
    with pytest.raises(QueryError, match='different source file') as failure:
        library.replay(page['manifest'])
    assert failure.value.code == 'source_changed'
    assert not (archive.parent / 'unrelated').exists()
    with pytest.raises(QueryError) as failure:
        library.query('gamma.d1m_m1', Z=27, A=59)
    assert failure.value.code == 'missing_file'


def test_iter_pages_rejects_a_different_source_with_the_same_digest(tmp_path):
    gamma = tmp_path / 'gamma'
    gamma.mkdir()
    relative = 'gdr-parameters&errors-exp-SLO.dat'
    source = gamma / relative
    source.write_text(
        '# Z A El Reac E1 CS1 W1 E2 CS2 W2 E_{min}-E_{max} Ref\n'
        ' 6 12 C 0 22.79 15.7 3.62 13.0 - 25.0 63Bur\n'
        '          0.07 0.7 0.28\n'
        ' 6 12 C 2 22.64 19.9 3.39 20.1 - 25.0 03Var\n'
        '          0.09 0.8 0.42\n'
    )
    library = RiplLibrary.open(tmp_path)
    pages = library.iter_pages('gamma.experiment_slo_errors', Z=6, A=12, limit=1)
    assert next(pages)['next_offset'] == 1
    source.rename(gamma / 'gdr-parameters-exp-SLO.dat')
    with pytest.raises(QueryError, match='different source was selected') as failure:
        next(pages)
    assert failure.value.code == 'source_changed'


def test_hfb_spin_slice_uses_source_labels(libraries):
    old, _ = libraries
    folder = old.path / 'densities/level-densities-hfb'
    folder.mkdir(parents=True)
    (folder / 'z008.tab').write_text(
        '*  Z=  8 A= 17: Positive-Parity Spin-dependent Level Density *\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=01/2 J=03/2\n'
        ' 0.25 0.112 6.0 49.3 669.0 2.5 3.5\n'
    )
    page = old.query('densities.hfb', Z=8, A=17, parity='positive', spin='3/2')
    block = page['records'][0]['positive_parity']
    assert block['rho_J'] == [[3.5]]
    assert block['spin_labels'] == ['03/2']
    assert block['rho_tot'] == [669.0]


# Copied from RIPL-4 gamma/gdr_parameters&errors_exp_slo.dat, where the last
# uncertainty of the 1969Gor fit is printed as NaN.
V51_FIT = (
    '  23  51 V  4b    18.38    3.93   0.597   73.27  110.63   47.90   0.000    0.00   0.597  11.0 - 24.5  1969Gor\n'
)
V51_ERRORS = (
    '                   0.02    0.05   0.006    1.19  197.90   73.79   0.141     NaN   0.141\n'
)


def test_an_uncertainty_printed_as_nan_does_not_lose_the_fit(tmp_path, capsys):
    from riplpy.cli import main
    from riplpy.gamma import exp

    source = tmp_path / config.DATA_FILES['gdr_parameters_errors_exp_slo']
    source.parent.mkdir(parents=True)
    source.write_text('#  Values and errors. Second line for each isotope is uncertainties of\n' + V51_FIT + V51_ERRORS)
    page = RiplLibrary.open(tmp_path, 'ripl4').query('gamma.experiment_slo_errors', nuclide='V-51')
    (fit,) = page['records']
    assert (fit['reference'], fit['Er2'], fit['dCSp2']) == ('1969Gor', 110.63, None)
    assert (fit['dWr1'], fit['dEr2']) == (.05, 197.9)
    assert main(['--path', str(tmp_path), '--release', 'ripl4', 'query',
                 'gamma.experiment_slo_errors', '--jsonl']) == 0
    assert len(capsys.readouterr().out.splitlines()) == 1

    saved = tmp_path / 'saved.dat'
    exp.load_slo(file_path=str(source), errors=True).save(str(saved))
    assert exp.load_slo(file_path=str(saved), errors=True).get_fits(Nuclide(Z=23, A=51))[0].dCSp2 is None


@pytest.mark.parametrize('dataset, quantity, unit', [
    ('gamma.d1m_e1', 'initial_excitation_energy', 'MeV'),
    ('gamma.d1m_m1', 'temperature_limit', None),
    ('gamma.smlo_e1', 'nuclear_temperature', 'MeV'),
    ('gamma.smlo_m1', 'temperature_limit', None),
])
def test_strength_columns_are_described_per_dataset(libraries, dataset, quantity, unit):
    """D1M E1 columns are excitation energies (U=002MeV), not temperatures,
    and labels such as T>0 carry no unit."""
    _, new = libraries
    description = new.describe_dataset(dataset)
    assert description['axes']['columns'] == {'fields': ['T'], 'quantity': quantity, 'unit': unit}
    assert description['fields']['T']['unit'] is None


def test_legacy_strength_reports_one_unit(libraries):
    old, _ = libraries
    assert old.describe_dataset('gamma.gsf')['fields']['fE1']['unit'] == 'mb/MeV'


def test_older_optical_files_say_that_the_reference_numbers_do_not_match(ripl_path, tmp_path):
    """Potential 2405 of Koning has number 14, which is Becchetti and Greenlees in that list."""
    import shutil
    folder = tmp_path / 'optical' / 'om-data'
    folder.mkdir(parents=True)
    for name in ('om-index.txt', 'om-references.txt', 'om-parameter-u.dat'):
        shutil.copy(Path(ripl_path) / 'optical' / 'om-data' / name, folder)
    library = RiplLibrary.open(tmp_path, version='ripl4')
    for dataset, identifier in (('optical.index', 2405), ('optical.references', 14)):
        with pytest.warns(UserWarning, match='reference number'):
            page = library.query(dataset, identifier=identifier)
        assert 'optical.potentials' in page['warnings'][0]
        with pytest.warns(UserWarning, match='reference number'):
            assert library.replay(page['manifest'])['records'] == page['records']
    assert 'warnings' not in library.query('optical.potentials', identifier=2405)
    assert 'warnings' not in RiplLibrary.open(ripl_path).query('optical.index', identifier=2405)


@pytest.fixture
def older_optical_files(ripl_path, tmp_path):
    folder = tmp_path / 'optical' / 'om-data'
    folder.mkdir(parents=True)
    for name in ('om-index.txt', 'om-references.txt'):
        (folder / name).write_bytes((Path(ripl_path) / 'optical' / 'om-data' / name).read_bytes())
    return folder


@pytest.mark.parametrize('dataset, identifier, companion', [
    ('optical.index', 2405, 'om-references.txt'), ('optical.references', 14, 'om-index.txt')])
def test_replay_keeps_the_citation_warning_without_the_companion_file(
        older_optical_files, dataset, identifier, companion):
    """The warning comes from comparing two files, and the checksum of the source covers only one."""
    library = RiplLibrary.open(older_optical_files.parents[1], version='ripl4')
    with pytest.warns(UserWarning, match='reference number'):
        page = library.query(dataset, identifier=identifier)
    with pytest.warns(UserWarning, match='reference number'):
        again = library.replay(json.loads(json.dumps(page['manifest'])))
    assert again['warnings'] == page['warnings']
    assert again['verification'] == {**REPLAYED, 'references': 'verified'}

    path = older_optical_files / companion
    content = path.read_bytes()
    path.write_bytes(content + b'\n')
    with pytest.warns(UserWarning, match='reference number'):
        changed = library.replay(page['manifest'])
    assert changed['verification'] == {**REPLAYED, 'references': 'changed'}
    assert page['warnings'][0] in changed['warnings']

    path.unlink()
    with pytest.warns(UserWarning, match=companion):
        without = library.replay(page['manifest'])
    assert without['records'] == page['records']
    assert without['verification'] == {**REPLAYED, 'references': 'missing'}
    assert without['warnings'][0] == page['warnings'][0]
    assert companion in without['warnings'][1]


def test_reference_numbers_that_cannot_be_checked_give_a_warning(older_optical_files):
    (older_optical_files / 'om-references.txt').unlink()
    library = RiplLibrary.open(older_optical_files.parents[1], version='ripl4')
    with pytest.warns(UserWarning, match='om-references.txt'):
        page = library.query('optical.index', identifier=2405)
    assert 'could not be checked' in page['warnings'][0]
    assert 'references' not in page['manifest']
    page['manifest'].pop('warnings')  # as saved by earlier versions
    with pytest.warns(UserWarning, match='om-references.txt'):
        assert library.replay(page['manifest'])['verification']['references'] == 'missing'


def test_manifest_with_a_damaged_companion_is_refused(older_optical_files):
    library = RiplLibrary.open(older_optical_files.parents[1], version='ripl4')
    with pytest.warns(UserWarning):
        manifest = library.query('optical.index', identifier=2405)['manifest']
    for key, value in (('references', 'om-references.txt'), ('references', {'file': 1, 'sha256': 'x'}),
                       ('warnings', 'text'), ('warnings', [1])):
        with pytest.raises(QueryError) as caught:
            library.replay({**manifest, key: value})
        assert caught.value.code == 'invalid_manifest'


def test_an_explicit_release_selects_the_same_files_everywhere(tmp_path, monkeypatch):
    """A tree with part of RIPL-4 and all of RIPL-3. Without a release the RIPL-3 files may fill in."""
    monkeypatch.setattr(config, '_ripl_version_override', None)
    for name in ('masses/mass-ame20.dat', 'optical/om-data/om-parameter-u.dat',
                 'optical/om-parameter-u.dat', 'optical/omp-index-RIPL-ID.txt',
                 'optical/references-RIPL-ID.txt', 'resonances/resonances0.dat'):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text('#')
    keys = {'om_index': 'optical.index', 'om_references': 'optical.references',
            'om_parameter_u': 'optical.potentials', 'resonances_swave': 'resonances.swave'}
    legacy = config.resolve_data_file_path('resonances_swave', directory=str(tmp_path))
    assert legacy.endswith('resonances0.dat')
    for release in ('ripl3', 'ripl4'):
        config.set_version(release)
        library = RiplLibrary.open(tmp_path, version=release)
        for key, dataset in keys.items():
            path = Path(config.resolve_data_file_path(key, directory=str(tmp_path)))
            assert path.relative_to(tmp_path).as_posix() in library._paths(library._spec(dataset)), (release, key)


def test_slice_of_an_unreadable_density_is_an_error(tmp_path):
    """It was an empty slice, as if the table had no grid point in the range."""
    folder = tmp_path / 'densities' / 'total' / 'bsk14-comb'
    folder.mkdir(parents=True)
    (folder / 'z026.tab').write_text(''.join(
        f'  *  Z= 26 A= 56: {parity}-Parity Spin-dependent Level Density [MeV-1]  *\n'
        ' U[MeV]  T[MeV]  NCUMUL   RHOOBS   RHOTOT     J=00     J=01\n   0.25  0.5?? damaged\n\n'
        for parity in ('Positive', 'Negative')))
    library = RiplLibrary.open(tmp_path, version='ripl4')
    for options in ({'energy': (0, 1)}, {'parity': 'positive'}, {'spin': '1'}):
        with pytest.warns(UserWarning, match='could not be read') if 'energy' in options else nullcontext():
            with pytest.raises(QueryError) as caught:
                library.query('densities.bsk14_comb', nuclide='Fe-56', **options)
        assert caught.value.code == 'source_unreadable'
