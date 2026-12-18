"""Reproducible comparison and portable analysis bundle tests."""

from hashlib import sha256
import json
from shutil import copytree

import pytest

from riplpy import QueryError, RiplLibrary
from riplpy.analysis import AnalysisBundle, compare_chain
from riplpy.cli import main
from riplpy.masses import ame20, frdm12, frdm95
from tests.checksums import accept


@pytest.fixture
def mass_installations(tmp_path):
    old, new = tmp_path / 'old', tmp_path / 'new'
    (old / 'masses').mkdir(parents=True)
    (new / 'masses').mkdir(parents=True)
    for root, data, filename, values in (
        (old, frdm95, 'mass-frdm95.dat', [(-65.0, 68), (-69.0, 70)]),
        (new, frdm12, 'mass-frdm12.dat', [(-66.0, 68), (-64.0, 69)]),
    ):
        (root / 'masses' / filename).write_text(''.join(
            data.writer.write([32, A, 'Ge', 0, 0.0, 0.0, model, 0.0, 0.0, 0.0, 0.0, 0.0]) + '\n'
            for model, A in values
        ))
    (new / 'masses/mass-ame20.dat').write_text(''.join(
        ame20.writer.write([32, A, 'Ge', flag, mass, error]) + '\n'
        for A, flag, mass, error in [(68, 2, -67.0, 0.002), (69, 1, -63.5, 0.04)]
    ))
    accept(tmp_path)
    return RiplLibrary.open(old), RiplLibrary.open(new)


def test_chain_declares_comparable_quantities_and_preserves_missing_inputs(mass_installations):
    old, new = mass_installations
    comparison = compare_chain(new, 'masses.frdm2012', 'masses.frdm1995', element='germanium',
                               other_library=old, reference_dataset='masses.ame20')
    assert comparison.summary == {
        'rows': 3, 'paired_models_or_tables': 1, 'measured_reference': 1, 'recommended_reference': 1,
    }
    assert comparison.rows[0]['left_minus_right'] == -1.0
    assert comparison.rows[0]['left_minus_reference'] == 1.0
    assert comparison.rows[0]['reference_uncertainty'] == 0.002
    assert comparison.rows[2]['reference_status'] == 'missing'
    assert comparison.rows[2]['left_minus_right'] is None
    assert comparison.rows[0]['left_uncertainty'] is None
    with pytest.raises(QueryError) as incompatible:
        compare_chain(new, 'masses.frdm2012', 'resonances.swave', element='Ge')
    assert incompatible.value.code == 'incompatible_quantity'
    no_experiment = compare_chain(new, 'masses.frdm2012', 'masses.frdm2012',
                                  element=32, left_field='Mexp')
    assert no_experiment.rows[0]['left_status'] == 'unreported'
    assert no_experiment.rows[0]['left'] is None


def test_bundle_cli_replays_relocated_input_and_checks_artifact_and_row_integrity(
        mass_installations, tmp_path, capsys):
    parquet = pytest.importorskip('pyarrow.parquet')
    pytest.importorskip('matplotlib')
    old, new = mass_installations
    output = tmp_path / 'comparison'
    assert main(['compare-chain', 'masses.frdm2012', 'masses.frdm1995',
                 '--path', str(new.path), '--other-path', str(old.path), '--element', '32',
                 '--reference', 'masses.ame20', '--bundle', str(output), '--ro-crate']) == 0
    assert json.loads(capsys.readouterr().out)['summary']['rows'] == 3
    assert (output / 'residuals.png').read_bytes().startswith(b'\x89PNG')
    assert (output / 'ro-crate-metadata.json').is_file()
    table = parquet.read_table(output / 'comparison.parquet')
    assert table.num_rows == 3
    assert json.loads(table.schema.metadata[b'riplpy.units'])['left'] == 'MeV'
    relocated = copytree(old.path, tmp_path / 'relocated')
    assert main(['bundle', 'verify', str(output), '--source', f'ripl3={relocated}',
                 '--source', f'ripl4={new.path}']) == 0
    verified = json.loads(capsys.readouterr().out)
    assert verified['verified_artifacts'] == 6
    assert verified['reproduced'] == ['README.md', 'comparison.csv', 'comparison.parquet', 'manifest.json']
    assert verified['checksum_only'] == ['residuals.png', 'ro-crate-metadata.json']

    source = relocated / 'masses/mass-frdm95.dat'
    original = source.read_bytes()
    source.write_bytes(original + b'\n')
    with pytest.raises(QueryError) as changed:
        AnalysisBundle(output).verify({'ripl3': relocated, 'ripl4': new})
    assert changed.value.code == 'source_changed'
    source.write_bytes(original)

    csv_file = output / 'comparison.csv'
    csv_file.write_bytes(csv_file.read_bytes() + b'changed\n')
    with pytest.raises(QueryError) as changed:
        AnalysisBundle(output).verify({'ripl3': relocated, 'ripl4': new})
    assert changed.value.code == 'artifact_changed'
    index_path = output / 'bundle.json'
    index = json.loads(index_path.read_text())
    index['artifacts']['comparison.csv'] = sha256(csv_file.read_bytes()).hexdigest()
    index_path.write_text(json.dumps(index))
    with pytest.raises(QueryError) as changed:
        AnalysisBundle(output).verify({'ripl3': relocated, 'ripl4': new})
    assert changed.value.code == 'result_changed'


def _record_checksum(bundle, name):
    index = json.loads((bundle / 'bundle.json').read_text())
    index['artifacts'][name] = sha256((bundle / name).read_bytes()).hexdigest()
    (bundle / 'bundle.json').write_text(json.dumps(index))


@pytest.mark.parametrize('kind', ['int64', 'int32', 'uint8'])
def test_element_accepts_a_numpy_integer(mass_installations, kind):
    numpy = pytest.importorskip('numpy')
    old, new = mass_installations
    tables = ('masses.frdm2012', 'masses.frdm1995')
    result = compare_chain(new, *tables, element=getattr(numpy, kind)(32), other_library=old)
    assert result.rows == compare_chain(new, *tables, element=32, other_library=old).rows
    assert type(result.recipe['Z']) is int
    for wrong in (True, 32.0, numpy.float64(32), numpy.int64(0)):
        with pytest.raises(QueryError, match='proton number'):
            compare_chain(new, *tables, element=wrong, other_library=old)


@pytest.fixture
def bundle(mass_installations, tmp_path):
    pytest.importorskip('pyarrow.parquet')
    pytest.importorskip('matplotlib')
    old, new = mass_installations
    result = compare_chain(new, 'masses.frdm2012', 'masses.frdm1995', element=32,
                           other_library=old, reference_dataset='masses.ame20')
    return result.write_bundle(tmp_path / 'bundle'), {'ripl3': old, 'ripl4': new}


def _edit_parquet(path, edit):
    import pyarrow as pa
    from pyarrow import parquet

    table = parquet.read_table(path)
    parquet.write_table(edit(table, pa), path)


@pytest.mark.parametrize('edit', [
    # One residual raised by 1000 MeV.
    lambda table, pa: pa.Table.from_pylist(
        [{**row, 'left_minus_right': row['left_minus_right'] and row['left_minus_right'] + 1000}
         for row in table.to_pylist()], schema=table.schema),
    lambda table, pa: table.slice(1),
    lambda table, pa: table.replace_schema_metadata({
        **table.schema.metadata, b'riplpy.units': b'{"left": "keV"}'}),
    lambda table, pa: table.drop_columns(['reference_status']),
], ids=['value', 'missing row', 'units', 'missing column'])
def test_verification_compares_the_parquet_table_with_the_sources(bundle, edit):
    """An index rebuilt after the edit must not make the altered table pass."""
    path, sources = bundle
    AnalysisBundle(path).verify(sources)
    _edit_parquet(path / 'comparison.parquet', edit)
    _record_checksum(path, 'comparison.parquet')
    with pytest.raises(QueryError, match='comparison.parquet') as changed:
        AnalysisBundle(path).verify(sources)
    assert changed.value.code == 'result_changed'


def _rewrite_as(path, version, *, result_checksums):
    """Give a bundle the contents that another RIPLpy version would have written."""
    manifest = json.loads((path / 'manifest.json').read_text())
    manifest['reader_version'] = version
    for pages in manifest['inputs'].values():
        for page in pages:
            page['manifest']['reader']['version'] = page['manifest']['source']['riplpy_version'] = version
            if not result_checksums:
                del page['manifest']['result']
    (path / 'manifest.json').write_text(json.dumps(manifest))
    _record_checksum(path, 'manifest.json')
    digest = sha256((path / 'manifest.json').read_bytes()).hexdigest()
    _edit_parquet(path / 'comparison.parquet', lambda table, pa: table.replace_schema_metadata({
        **table.schema.metadata, b'riplpy.manifest.sha256': digest.encode()}))
    _record_checksum(path, 'comparison.parquet')


@pytest.mark.parametrize('version, result_checksums', [('0.8', False), ('99.0', True)])
def test_bundles_of_other_versions_are_verified_by_their_numbers(bundle, version, result_checksums):
    path, sources = bundle
    _rewrite_as(path, version, result_checksums=result_checksums)
    (path / 'README.md').write_text('Text of another version')
    _record_checksum(path, 'README.md')
    report = AnalysisBundle(path).verify(sources)
    assert report['reader_version'] == version and report['verified_rows'] == 3
    assert 'README.md' in report['checksum_only']
    assert {'comparison.csv', 'comparison.parquet', 'manifest.json'} <= set(report['reproduced'])


def test_different_numbers_name_the_version_that_wrote_the_bundle(bundle):
    path, sources = bundle
    manifest = json.loads((path / 'manifest.json').read_text())
    manifest['inputs']['left'][0]['records_sha256'] = '0' * 64
    (path / 'manifest.json').write_text(json.dumps(manifest))
    _rewrite_as(path, '99.0', result_checksums=False)
    with pytest.raises(QueryError, match='99.0') as changed:
        AnalysisBundle(path).verify(sources)
    assert changed.value.code == 'result_changed'


def test_verification_reports_an_unreadable_parquet_table(bundle):
    path, sources = bundle
    (path / 'comparison.parquet').write_bytes(b'not a parquet file')
    _record_checksum(path, 'comparison.parquet')
    with pytest.raises(QueryError, match='comparison.parquet') as changed:
        AnalysisBundle(path).verify(sources)
    assert changed.value.code == 'invalid_bundle'


def test_verification_rebuilds_the_summary(bundle):
    path, sources = bundle
    readme = path / 'README.md'
    readme.write_text(readme.read_text(encoding='utf-8').replace('1 paired', '9 paired'), encoding='utf-8')
    _record_checksum(path, 'README.md')
    with pytest.raises(QueryError, match='README.md') as changed:
        AnalysisBundle(path).verify(sources)
    assert changed.value.code == 'result_changed'


def test_verification_checks_the_summary_and_units_of_the_manifest(bundle):
    path, sources = bundle
    manifest = json.loads((path / 'manifest.json').read_text())
    manifest['units']['left'] = 'keV'
    (path / 'manifest.json').write_text(json.dumps(manifest))
    _record_checksum(path, 'manifest.json')
    with pytest.raises(QueryError, match='manifest') as changed:
        AnalysisBundle(path).verify(sources)
    assert changed.value.code == 'result_changed'


def test_comparison_and_bundle_name_a_damaged_source(mass_installations, tmp_path):
    pytest.importorskip('pyarrow.parquet')
    pytest.importorskip('matplotlib')
    old, new = mass_installations
    path = new.path / 'masses/mass-frdm12.dat'
    path.write_text(path.read_text().splitlines(True)[0])
    with pytest.warns(UserWarning, match='mass-frdm12.dat has changed'):
        result = compare_chain(new, 'masses.frdm2012', 'masses.frdm1995', element=32, other_library=old)
    note, = result.as_dict()['warnings']
    assert note.startswith('masses/mass-frdm12.dat has changed')
    bundle = result.write_bundle(tmp_path / 'bundle')
    assert note in (bundle / 'README.md').read_text()
    assert json.loads((bundle / 'manifest.json').read_text())['warnings'] == [note]
    # The same table passes once it is accepted, because its numbers did not change.
    accept(new.path)
    assert AnalysisBundle(bundle).verify({'ripl3': old, 'ripl4': new})['verified_rows'] == 2
