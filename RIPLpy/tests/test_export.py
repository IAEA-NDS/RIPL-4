# -*- coding: utf-8 -*-
"""Tests for uniform ML/AI export across scalar and array/spectral databases.

These guard the cross-section ingestion guarantee: every database — whether it
stores scalar dataclass entries or array/spectral packets — must export
uniformly via to_dataframe()/to_json()/to_records(), and the top-level
riplpy.to_dataframe(spec)/to_records(spec) dispatch must work.
"""

import json
import os

import pytest

import riplpy
import riplpy.masses as masses
import riplpy.gamma as gamma
import riplpy.fission as fission
from riplpy.collections import Nuclide
from riplpy.db import PacketEntry
from riplpy.db import Database


class TestScalarExport:
    """Scalar dataclass-entry databases (the original ML-ready path)."""

    def test_ame20_to_dataframe(self, ripl_path):
        db = masses.ame20.load(directory=ripl_path)
        df = db.to_dataframe()
        assert df.shape[0] == len(db.data)
        assert 'n.Z' in df.columns and 'n.A' in df.columns
        assert df.attrs['units'] == {'Mexp': 'MeV', 'Err': 'MeV'}

    def test_ame20_to_json_none_safe(self, ripl_path, temp_output_dir):
        # frdm12 has None deformation fields - must serialize without crashing
        db = masses.frdm12.load(directory=ripl_path)
        out = os.path.join(temp_output_dir, "frdm12.json")
        db.to_json(out)
        records = json.load(open(out))
        assert isinstance(records, list) and len(records) > 0
        # at least one record should carry an explicit null
        assert any(any(v is None for v in r.values()) for r in records[:50])


class TestSpectralExport:
    """Array/spectral databases must now export uniformly (CR-1/CR-2/CR-4)."""

    def test_d1m_packetentry_uniform(self, ripl_path):
        db = gamma.d1m.load_element(Z=26, directory=ripl_path)
        n, entry = next(iter(db.data.items()))
        # Uniform entry interface
        assert isinstance(entry, PacketEntry)
        assert hasattr(entry, 'as_dict') and hasattr(entry, 'field_info')
        # Backwards-compatible dict-style AND attribute access
        assert entry['U'] is not None
        assert entry.U is entry['U']
        entry.U = ['updated']
        assert entry['U'] == ['updated']
        # _field_info is populated (ML/LLM schema)
        assert len(entry.field_info()) > 0

    def test_keyed_packet_exports_keep_nuclide_identity(self, tmp_path):
        import csv
        n = Nuclide(Z=82, A=208)
        db = Database()
        db.data[n] = PacketEntry({'U': [1.0, 2.0], 'fE1': [0.1, 0.2]})
        flat = db.to_flat_list()[0]
        assert flat['n.Z'] == 82
        assert flat['n.A'] == 208
        json_path = tmp_path / 'packets.json'
        db.to_json(str(json_path))
        assert json.loads(json_path.read_text())[0]['n']['Z'] == 82
        compact_path = tmp_path / 'packets-compact.json'
        db.to_json(str(compact_path), indent=None)
        assert json.loads(compact_path.read_text())[0]['n']['Z'] == 82
        csv_path = tmp_path / 'packets.csv'
        db.to_csv(str(csv_path))
        with csv_path.open(newline='') as stream:
            csv_record = next(csv.DictReader(stream))
            assert csv_record['n.A'] == '208'
            assert csv_record['U'] == '[1.0, 2.0]'

    def test_filter_by_range_uses_nuclide_key(self):
        n = Nuclide(Z=82, A=208)
        db = Database()
        db.data[n] = PacketEntry({'U': [1.0], 'fE1': [0.1]})
        assert db.filter_by_range('Z', 80, 90).data == db.data

    def test_packet_database_metadata_works_when_empty(self):
        from riplpy.gamma.d1m import Database as D1MDatabase
        db = D1MDatabase()
        assert 'Fields:' in db.info()
        assert 'Entry Fields' in db.describe()
        assert 'U' in db.info()
        assert 'U' in db.describe()
        from riplpy.gamma.d1m import Entry
        db.data[Nuclide(Z=82, A=208)] = Entry({'U': [1.0], 'fE1': [0.1]})
        assert 'U' in db.info()
        assert 'U' in db.describe()

    def test_schema_and_iterator_exports(self):
        from riplpy.gamma.d1m import Database as D1MDatabase
        db = D1MDatabase()
        n = Nuclide(Z=82, A=208)
        db.data[n] = PacketEntry({'U': [1.0, 2.0], 'fE1': [0.1, 0.2]})

        schema = db.schema()
        assert schema['entry_type'] == 'Entry'
        assert schema['key_type'] == 'Nuclide'
        assert schema['key_fields'] == ['Z', 'N']
        assert schema['fields']['U']['sample_shape'] == [2]
        assert schema['capabilities']['readable'] is True
        assert schema['capabilities']['writable'] is False

        assert list(db.iter_entries()) == [(n, db.data[n])]
        assert list(db.iter_records()) == db.to_list()
        assert list(db.iter_records(flatten=True)) == db.to_flat_list()

        list_db = Database({n: [{'value': 1}, {'value': 2}]})
        assert len(list(list_db.iter_entries())) == 1
        assert list(list_db.iter_entries(explode_lists=True)) == [
            (n, {'value': 1}), (n, {'value': 2})]

    def test_read_only_database_save_has_clear_error(self, tmp_path):
        from riplpy.gamma.d1m import Database as D1MDatabase
        db = D1MDatabase()
        output = tmp_path / 'unsupported.dat'
        with pytest.raises(NotImplementedError, match='read-only'):
            db.save(str(output))
        assert not output.exists()

    def test_d1m_to_dataframe_and_records(self, ripl_path):
        db = gamma.d1m.load_element(Z=26, directory=ripl_path)
        df = db.to_dataframe()
        assert df.shape[0] == len(db.data)
        recs = db.to_list()
        assert len(recs) == len(db.data)
        # Array fields stay native lists (not JSON strings) for ML use
        assert isinstance(recs[0]['U'], list)

    def test_psf_list_valued_explodes(self, ripl_path):
        # PSF stores a list of measurements per nucleus; export must emit one
        # record per dataset, not one giant cell.
        db = gamma.psf.load_category('oslo', directory=ripl_path)
        n_datasets = sum(len(v) if isinstance(v, list) else 1
                         for v in db.data.values())
        df = db.to_dataframe()
        assert df.shape[0] == n_datasets
        recs = db.to_list()
        assert len(recs) == n_datasets


def test_repeated_fits_preserved_across_export_formats(tmp_path):
    import csv

    from riplpy.gamma.exp import Entry, SLO_Database

    nucleus = Nuclide(Z=82, A=208)
    primary = Entry(n=nucleus, Er1=13.0)
    db = SLO_Database({nucleus: primary})
    db.fits[nucleus].append(Entry(n=nucleus, Er1=14.0))
    assert [row['occurrence'] for row in db.to_list()] == [0, 1]
    assert [row['occurrence'] for row in db.to_list(all_fits=False)] == [0]
    assert db.filter_by_range('Z', 82, 82).to_list() == db.to_list()
    json_path = tmp_path / 'fits.json'
    db.to_json(json_path)
    assert json.loads(json_path.read_text()) == db.to_list()
    csv_path = tmp_path / 'fits.csv'
    db.to_csv(csv_path, all_fits=True)
    with csv_path.open(newline='') as stream:
        assert [row['occurrence'] for row in csv.DictReader(stream)] == ['0', '1']

    pytest.importorskip('pandas')
    frame = db.to_dataframe()
    assert frame['occurrence'].tolist() == [0, 1]
    assert frame.attrs['fit_selection'] == 'all'
    assert db.to_dataframe(all_fits=False)['Er1'].tolist() == [13.0]

    pytest.importorskip('numpy')
    assert list(db.to_numpy()['occurrence']) == [0, 1]
    assert list(db.to_numpy(all_fits=False)['Er1']) == [13.0]


class TestNumpyExport:
    """to_numpy(): structured array (default) and float feature matrix."""

    def test_structured_array_columns_and_dtypes(self, ripl_path):
        np = pytest.importorskip("numpy")
        db = masses.ame20.load(directory=ripl_path)
        arr = db.to_numpy()
        assert isinstance(arr, np.ndarray)
        assert len(arr) == len(db.data)
        # Z/A/symbol come first, mirroring to_dataframe
        assert arr.dtype.names[:3] == ('n.Z', 'n.A', 'n.symbol')
        # inferred dtypes: int Z, float mass, object symbol
        assert arr['n.Z'].dtype == np.int64
        assert arr['Mexp'].dtype == np.float64
        assert arr['n.symbol'].dtype == object

    def test_feature_matrix_is_dense_float(self, ripl_path):
        np = pytest.importorskip("numpy")
        db = masses.ame20.load(directory=ripl_path)
        X, cols = db.to_numpy(structured=False)
        assert X.dtype == np.float64
        assert X.shape == (len(db.data), len(cols))
        # non-numeric columns are dropped
        assert 'n.symbol' not in cols
        assert 'n.Z' in cols and 'Mexp' in cols

    def test_none_gaps_become_nan(self, ripl_path):
        np = pytest.importorskip("numpy")
        # frdm12 has None deformation fields -> numeric column with NaN gaps
        db = masses.frdm12.load(directory=ripl_path)
        arr = db.to_numpy()
        assert arr['beta2'].dtype == np.float64
        assert np.isnan(arr['beta2']).any()

    def test_spectral_object_column_stacks(self, ripl_path):
        np = pytest.importorskip("numpy")
        db = gamma.d1m.load_element(Z=26, directory=ripl_path)
        arr = db.to_numpy()
        # ragged/array fields are preserved as object cells...
        assert arr['fE1'].dtype == object
        # ...and stack into a dense (n_nuclei, n_energy) matrix when aligned
        spectra = np.stack(arr['fE1'])
        assert spectra.ndim == 2 and spectra.shape[0] == len(db.data)

    def test_top_level_to_numpy_dispatch(self, ripl_path):
        np = pytest.importorskip("numpy")
        riplpy.set_path(ripl_path)
        masses.load(directory=ripl_path)
        arr = riplpy.to_numpy('masses.ame20')
        assert isinstance(arr, np.ndarray) and len(arr) > 0
        X, cols = riplpy.to_numpy('masses.ame20', structured=False)
        assert X.shape[0] == len(arr)


class TestUniformDispatch:
    """Top-level riplpy.to_dataframe(spec)/to_records(spec) (IM-3)."""

    def test_to_dataframe_spec(self, ripl_path):
        riplpy.set_path(ripl_path)
        masses.load(directory=ripl_path)
        df = riplpy.to_dataframe('masses.ame20')
        assert df.shape[0] > 0

    def test_to_records_spec(self, ripl_path):
        riplpy.set_path(ripl_path)
        fission.load(directory=ripl_path)
        recs = riplpy.to_records('fission.bskg3_barriers')
        assert isinstance(recs, list) and len(recs) > 0

    def test_to_dataframe_unloaded_raises(self, ripl_path):
        # A heavy DB that riplpy.load() leaves as None -> clear ValueError,
        # not a crash. (An empty-but-loaded legacy DB instead exports an
        # empty frame, which is the correct non-surprising behavior.)
        riplpy.set_path(ripl_path)
        gamma.load(directory=ripl_path)  # include_heavy=False -> smlo_e1 is None
        with pytest.raises(ValueError):
            riplpy.to_dataframe('gamma.smlo_e1')

    def test_empty_legacy_db_exports_empty_frame(self, ripl_path):
        # RIPL-3 legacy mass models load as an empty Database (not None);
        # exporting yields an empty DataFrame rather than raising.
        riplpy.set_path(ripl_path)
        masses.load(directory=ripl_path)
        df = riplpy.to_dataframe('masses.frdm1995')
        assert df.shape[0] == 0

    def test_public_api_surface(self):
        assert 'to_dataframe' in riplpy.__all__
        assert 'to_records' in riplpy.__all__
        assert 'Nuclide' in riplpy.__all__


class TestPacketEntry:
    """The generic uniform entry wrapper."""

    def test_dual_access_and_interface(self):
        e = PacketEntry({'U': [1.0, 2.0], 'fE1': [3.0, 4.0], 'n': Nuclide(Z=26, A=56)})
        assert e['U'] == [1.0, 2.0]
        assert e.U == [1.0, 2.0]
        assert 'U' in e
        assert set(e.fields()) == {'U', 'fE1', 'n'}
        d = e.as_dict
        assert d['fE1'] == [3.0, 4.0]
        assert 'U' in e.field_info()


def test_element_keys_are_exported_as_number_and_symbol(ripl_path, tmp_path):
    from riplpy import RiplLibrary, densities
    db = densities.egsm_norm.load(directory=ripl_path)
    assert db.to_list()[0] == {'element': {'Z': 11, 'symbol': 'Na'}, 'factor': 1.027}
    assert next(db.iter_records(flatten=True)) == {'element.Z': 11, 'element.symbol': 'Na', 'factor': 1.027}
    page = RiplLibrary.open(ripl_path).query('densities.egsm_norm', Z=11)
    assert page['records'] == [{'element': {'Z': 11, 'symbol': 'Na'}, 'factor': 1.027}]


def test_empty_table_replaces_an_older_csv_file(tmp_path):
    from riplpy.masses import ame20
    path = tmp_path / 'table.csv'
    path.write_text('from an earlier run\n')
    ame20.Database().to_csv(path)
    assert path.read_text() == ''
