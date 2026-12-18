# -*- coding: utf-8 -*-
"""Tests for the RIPLpy API.

Tests cover:
    #1: Convenience functions (get_mass, get_mass_entry, etc.)
    #2: Database discovery/introspection (list_sections, list_databases, list_nuclei)
    #3: Simplified configuration (set_path, get_path)
    #4: Query/filter methods (filter, filter_by_range, find, count)

Note: These tests load only the specific databases needed rather than calling
riplpy.load() to ensure fast test execution and test realistic usage patterns.
"""

import os
import pytest

import riplpy
import riplpy.masses as masses
import riplpy.densities as densities
import riplpy.gamma as gamma
import riplpy.fission as fission
import riplpy.resonances as resonances
from riplpy.collections import Nuclide, Nucleus, Element, ZNTuple


@pytest.mark.parametrize('selector', [Nuclide(Z=26, A=56), 'Fe56', (26, 56)])
def test_complete_nuclide_does_not_swallow_positional_model_or_wave(selector):
    with pytest.raises(ValueError, match='model or wave by keyword'):
        riplpy.get_mass(selector, 'frdm12')
    with pytest.raises(ValueError, match='model or wave by keyword'):
        riplpy.get_resonance(selector, 'p')


@pytest.mark.parametrize(('z', 'a', 'quantity'), [
    (0.29 * 100, 62, 'Proton number Z'),
    (28, 62.75, 'Mass number A'),
    ('Ni', 62.75, 'Mass number A'),
])
def test_mass_lookup_rejects_fractional_nuclear_counts(z, a, quantity):
    with pytest.raises(ValueError, match=quantity):
        riplpy.get_mass(z, a)


# =============================================================================
# API: Convenience Functions (Direct Loading Tests)
# =============================================================================

class TestConvenienceFunctionsDirectLoad:
    """Tests for convenience functions using direct database loading."""

    def test_get_mass_before_load_has_actionable_error(self, monkeypatch):
        from riplpy.db import _DbAccessor
        from riplpy.exceptions import NucleusNotFoundError

        monkeypatch.setattr(masses, 'db', _DbAccessor())
        with pytest.raises(NucleusNotFoundError, match=r'Call riplpy\.masses\.load'):
            riplpy.get_mass('68Ge')
        with pytest.raises(NucleusNotFoundError, match=r'Call riplpy\.masses\.load'):
            riplpy.get_mass_entry('68Ge')
        assert riplpy.get_masses(['68Ge'], skip_missing=True) == {}
        assert riplpy.get_mass_entries(['68Ge'], skip_missing=True) == {}

    def test_optional_database_getters_handle_missing_data(self, monkeypatch):
        """Scalar getters raise domain errors; batch getters honor skip_missing."""
        from riplpy.exceptions import NucleusNotFoundError, RiplFileNotFoundError

        n = Nuclide(Z=82, A=208)
        monkeypatch.setattr(masses.db, 'frdm1995', None, raising=False)
        with pytest.raises(NucleusNotFoundError, match="Mass model 'frdm95'"):
            riplpy.get_mass(n, model='frdm95')
        with pytest.raises(NucleusNotFoundError, match="Mass model 'frdm95'"):
            riplpy.get_mass_entry(n, model='frdm95')
        assert riplpy.get_masses([n], model='frdm95', skip_missing=True) == {}
        assert riplpy.get_mass_entries([n], model='frdm95', skip_missing=True) == {}

        monkeypatch.setattr(densities.db, 'bsfg', None, raising=False)
        assert riplpy.get_level_densities([n], model='bsfg', skip_missing=True) == {}

        monkeypatch.setattr(fission.db, 'empire_barriers', None, raising=False)
        assert riplpy.get_fission_barriers(
            [n], model='empire', skip_missing=True) == {}

        monkeypatch.setattr(resonances.db, 'swave', None, raising=False)
        assert riplpy.get_resonances([n], wave='s', skip_missing=True) == {}
        with pytest.raises(RiplFileNotFoundError, match='s-wave resonance database'):
            riplpy.get_resonances([n], wave='s')

    def test_element_membership_matches_nuclide_database_keys(self, monkeypatch):
        from riplpy.db import Database, _DbAccessor
        db = Database({Nuclide(Z=82, A=208): object()})
        assert riplpy._database_contains_nucleus(db, Element(Z=82))
        assert not riplpy._database_contains_nucleus(db, Element(Z=81))

        accessor = _DbAccessor()
        accessor.nuclide_keys = db
        monkeypatch.setattr(masses, 'db', accessor)
        monkeypatch.setattr(riplpy, 'sections', ('masses',))
        assert riplpy.in_ripl(Element(Z=82))
        assert riplpy.in_sections(Element(Z=82)) == ['masses']
        assert riplpy.in_dbs(Element(Z=82)) == [('masses', 'nuclide_keys')]

    def test_db_accessor_forgets_deleted_temporary_attributes(self):
        from riplpy.db import _DbAccessor
        accessor = _DbAccessor()
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(accessor, 'temporary_database', None, raising=False)
            assert list(accessor()) == ['temporary_database']
        assert list(accessor()) == []
        assert not accessor.has('temporary_database')

    def test_database_info_reports_loaded_and_deferred(self, monkeypatch):
        from riplpy.db import _DbAccessor, PacketEntry
        accessor = _DbAccessor()
        n = Nuclide(Z=82, A=208)
        loaded = gamma.d1m.Database()
        loaded.data[n] = PacketEntry({'U': [1.0], 'fE1': [0.1]})
        accessor.sample = loaded
        accessor.deferred = None
        monkeypatch.setattr(gamma, 'db', accessor)
        monkeypatch.setattr(gamma, '_deferred', ('deferred',))

        info = riplpy.database_info('gamma.sample')
        assert info['status'] == 'loaded'
        assert info['entries'] == 1
        assert info['schema']['fields']['U']['sample_type'] == 'list'
        assert info['readable'] is True
        assert info['writable'] is False

        deferred = riplpy.database_info('deferred', section='gamma')
        assert deferred['status'] == 'deferred'
        assert deferred['loaders'] == [
            'riplpy.gamma.load(directory=..., include_heavy=True)']

        monkeypatch.setattr(gamma, '_deferred', ())
        missing = riplpy.database_info('deferred', section='gamma')
        assert missing['status'] == 'missing'
        assert missing['loaded'] is False

    def test_top_level_iter_records_dispatch(self, monkeypatch):
        from riplpy.db import _DbAccessor, Database
        accessor = _DbAccessor()
        n = Nuclide(Z=82, A=208)
        db = Database({n: {'value': 3}})
        accessor.sample_records = db
        monkeypatch.setattr(gamma, 'db', accessor)
        assert list(riplpy.iter_records('gamma.sample_records')) == [
            {'n': {'Z': 82, 'A': 208, 'symbol': 'Pb'}, 'value': 3}]

    def test_top_level_export_fit_selection(self, monkeypatch):
        from riplpy.db import _DbAccessor, Database

        accessor = _DbAccessor()
        n = Nuclide(Z=82, A=208)
        accessor.sample_fits = Database({n: [{'value': 3}, {'value': 4}]})
        monkeypatch.setattr(gamma, 'db', accessor)
        name = 'gamma.sample_fits'
        assert [row['value'] for row in riplpy.to_records(name)] == [3, 4]
        assert [row['value'] for row in riplpy.iter_records(name, all_fits=False)] == [3]
        pytest.importorskip('pandas')
        assert list(riplpy.to_dataframe(name, all_fits=False)['value']) == [3]
        assert list(riplpy.to_numpy(name, all_fits=False)['value']) == [3]

    def test_database_info_infers_nonstandard_database_schema(self, monkeypatch):
        from types import SimpleNamespace
        from riplpy.db import _DbAccessor
        accessor = _DbAccessor()
        key = Nuclide(Z=82, A=208)
        accessor.custom = SimpleNamespace(data={key: {'barrier': 5.4}})
        monkeypatch.setattr(gamma, 'db', accessor)

        info = riplpy.database_info('gamma.custom')
        assert info['schema']['entry_type'] == 'dict'
        assert info['schema']['key_fields'] == ['Z', 'N']
        assert info['schema']['fields']['barrier']['sample_type'] == 'float'
        assert info['readable'] is True  # section loader is discoverable
        assert info['writable'] is False

    def test_list_nuclei_reports_unavailable_database(self, monkeypatch):
        monkeypatch.setattr(masses.db, 'frdm1995', None, raising=False)
        with pytest.raises(ValueError, match='unavailable'):
            riplpy.list_nuclei('masses.frdm1995')
        with pytest.raises(ValueError, match='unavailable'):
            riplpy.list_nuclei('frdm1995', section='masses')

    def test_get_mass_direct_load(self, ripl_path):
        """Test getting mass by loading database directly."""
        # Load only AME20
        db = masses.ame20.load(directory=ripl_path)

        # Get entry directly
        n = Nuclide(Z=82, A=208)
        entry = db.get(n)

        assert entry is not None
        assert entry.Mexp is not None
        # Pb-208 mass excess should be around -21.7 MeV
        assert -22.0 < entry.Mexp < -21.0

    def test_get_mass_frdm12(self, ripl_path):
        """Test getting mass from FRDM12 model."""
        db = masses.frdm12.load(directory=ripl_path)

        n = Nuclide(Z=82, A=208)
        entry = db.get(n)

        assert entry is not None
        assert entry.Mth is not None  # Theoretical mass

    def test_get_mass_different_models_compare(self, ripl_path):
        """Test comparing masses from different models."""
        ame = masses.ame20.load(directory=ripl_path)
        frdm = masses.frdm12.load(directory=ripl_path)

        n = Nuclide(Z=82, A=208)
        ame_mass = ame.get(n).Mexp
        frdm_mass = frdm.get(n).Mth

        # Both should exist and be reasonably close
        assert ame_mass is not None
        assert frdm_mass is not None
        assert abs(ame_mass - frdm_mass) < 3.0  # Within 3 MeV

    def test_get_level_density_direct(self, ripl_path):
        """Test getting level density parameters."""
        from riplpy.exceptions import RiplFileNotFoundError
        try:
            db = densities.bsfg.load(directory=ripl_path)
        except (FileNotFoundError, RiplFileNotFoundError):
            pytest.skip("BSFG data file (level-densities-bfmeff.dat) not present")

        # Na-24 is in the BSFG database
        n = Nuclide(Z=11, A=24)
        entry = db.get(n)

        assert entry is not None
        assert hasattr(entry, 'ainf') or hasattr(entry, 'a')

    def test_get_gdr_direct(self, ripl_path):
        """Test getting GDR parameters."""
        db = gamma.gdr.load(directory=ripl_path)

        # The legacy theoretical GDR file is not shipped in the github layout.
        if len(db.data) == 0:
            pytest.skip("gdr-parameters-theor.dat not present in github layout")

        # Pb-208 should have GDR parameters
        n = Nuclide(Z=82, A=208)
        entry = db.get(n)

        assert entry is not None
        assert hasattr(entry, 'E1')
        assert hasattr(entry, 'W1')

    def test_get_resonance_direct(self, ripl_path):
        """Test getting resonance parameters."""
        db = resonances.swave.load(directory=ripl_path)

        # Check if database has any data
        if len(db.data) > 0:
            # Get first available entry
            n = list(db.data.keys())[0]
            entry = db.get(n)
            assert entry is not None

    def test_keywords_select_frdm_and_resonance_wave(self, ripl_path, monkeypatch):
        iron = Nuclide(Z=26, A=56)
        monkeypatch.setattr(masses.db, 'ame20', masses.ame20.load(directory=ripl_path), raising=False)
        monkeypatch.setattr(masses.db, 'frdm2012', masses.frdm12.load(directory=ripl_path), raising=False)
        monkeypatch.setattr(resonances.db, 'swave', resonances.swave.load(directory=ripl_path), raising=False)
        monkeypatch.setattr(resonances.db, 'pwave', resonances.pwave.load(directory=ripl_path), raising=False)
        assert riplpy.get_mass(iron) == -60.607
        assert riplpy.get_mass(iron, model='frdm12') == -60.530
        assert riplpy.get_mass(26.0, 56.0, 'frdm12') == -60.530
        assert riplpy.get_resonance(iron, wave='s').D == 25400.0
        assert riplpy.get_resonance(iron, wave='p').D == 7700.0


# =============================================================================
# API: Discovery/Introspection
# =============================================================================

class TestDiscoveryIntrospection:
    """Tests for discovery/introspection functions."""

    def test_list_sections(self):
        """Test list_sections returns all RIPL sections."""
        sections = riplpy.list_sections()

        assert isinstance(sections, list)
        assert 'masses' in sections
        assert 'densities' in sections
        assert 'fission' in sections
        assert 'gamma' in sections
        assert 'levels' in sections
        assert 'resonances' in sections

    def test_list_databases_single_section(self, ripl_path):
        """Test list_databases for a single section after loading."""
        # Load just the masses section
        masses.load(directory=ripl_path)

        mass_dbs = riplpy.list_databases('masses')

        assert isinstance(mass_dbs, list)
        assert 'ame20' in mass_dbs
        assert len(mass_dbs) > 5  # Should have multiple mass models

    def test_list_databases_sorted(self, ripl_path):
        """Names come back in alphabetical order, the same on every run.

        They used to come from a set, whose order changes between runs.
        """
        masses.load(directory=ripl_path)
        mass_dbs = riplpy.list_databases('masses')
        assert mass_dbs == sorted(mass_dbs)
        for names in riplpy.list_databases().values():
            assert names == sorted(names)

    def test_list_databases_include_empty(self, ripl_path):
        """include_empty=False leaves out databases with no entries."""
        masses.load(directory=ripl_path)
        everything = riplpy.list_databases('masses')
        loaded = riplpy.list_databases('masses', include_empty=False)
        assert 'ame20' in loaded
        assert set(loaded) <= set(everything)
        for name in set(everything) - set(loaded):
            db = getattr(masses.db, name)
            assert db is None or len(db) == 0
        if len(masses.db.frdm1995) == 0:  # not shipped in RIPL-4
            assert 'frdm1995' in everything and 'frdm1995' not in loaded
        by_section = riplpy.list_databases(include_empty=False)
        assert by_section['masses'] == loaded

    def test_list_databases_invalid_section(self):
        """Test list_databases with invalid section raises ValueError."""
        with pytest.raises(ValueError, match="Unknown section"):
            riplpy.list_databases('invalid_section')

    def test_list_nuclei_after_load(self, ripl_path):
        """Test list_nuclei with explicit section after loading database."""
        # Load only AME20
        masses.ame20.load(directory=ripl_path)

        nuclei = riplpy.list_nuclei('ame20', section='masses')

        assert isinstance(nuclei, list)
        assert len(nuclei) > 1000  # AME should have many nuclei
        # All should be Nuclide objects
        assert all(isinstance(n, Nuclide) for n in nuclei)

    def test_list_nuclei_dotted_format(self, ripl_path):
        """Test list_nuclei with 'section.database' format."""
        masses.ame20.load(directory=ripl_path)

        nuclei = riplpy.list_nuclei('masses.ame20')

        assert isinstance(nuclei, list)
        assert len(nuclei) > 1000

    def test_list_nuclei_invalid_database(self, ripl_path):
        """Test list_nuclei with invalid database raises ValueError."""
        masses.ame20.load(directory=ripl_path)

        with pytest.raises(ValueError, match="not found"):
            riplpy.list_nuclei('invalid_database')

    def test_get_database(self, ripl_path):
        """Test get_database returns database object."""
        masses.ame20.load(directory=ripl_path)

        db = riplpy.get_database('ame20')

        assert db is not None
        assert hasattr(db, 'data')
        assert hasattr(db, 'get')
        assert len(db.data) > 0

    def test_get_database_dotted_format(self, ripl_path):
        """Test get_database with 'section.database' format."""
        masses.ame20.load(directory=ripl_path)

        db = riplpy.get_database('masses.ame20')

        assert db is not None
        assert len(db.data) > 0


# =============================================================================
# API: Simplified Configuration
# =============================================================================

class TestConfiguration:
    """Tests for configuration functions."""

    def test_get_path_returns_configured_path(self, ripl_path):
        """Test get_path returns the configured RIPL path."""
        # The conftest sets RIPL_LOCATION
        path = riplpy.get_path()

        assert path is not None
        assert os.path.isdir(path)

    def test_set_path_valid_directory(self, ripl_path):
        """Test set_path with valid directory."""
        # Save original
        original = riplpy.get_path()

        # Set to the same valid path (we know it exists)
        riplpy.set_path(ripl_path)

        assert riplpy.get_path() == os.path.abspath(ripl_path)

        # Restore original
        if original:
            riplpy.set_path(original)

    def test_set_path_invalid_directory(self):
        """Test set_path with invalid directory raises ValueError."""
        with pytest.raises(ValueError, match="does not exist"):
            riplpy.set_path('/nonexistent/path/to/ripl')

    def test_config_module_functions(self):
        """Test config module has required functions."""
        from riplpy import config

        assert hasattr(config, 'set_path')
        assert hasattr(config, 'get_path')
        assert hasattr(config, 'clear_path')
        assert hasattr(config, 'write_config_file')


# =============================================================================
# API: Threaded "quick" loading
# =============================================================================

class TestQuickThreadedLoad:
    """The quick=True path must populate databases in the *calling* process.

    Regression: the old implementation used multiprocessing.Pool, whose worker
    processes loaded the data into their own memory and discarded it, leaving
    the caller's module-level db accessors empty. It also ignored the explicit
    directory argument. The replacement uses a ThreadPoolExecutor (threads
    share memory) and forwards the directory to each section loader.
    """

    def test_parallel_load_populates_in_process(self, ripl_path):
        """_parallel_load (the per-thread worker) populates this process's db."""
        riplpy._parallel_load('resonances', ripl_path)
        assert resonances.db.swave is not None
        assert len(resonances.db.swave.data) > 0

    def test_parallel_load_honors_directory(self, ripl_path):
        """The directory argument is forwarded to the section loader."""
        # A bogus directory must not silently populate from a stale config.
        masses.db.ame20 = None
        riplpy._parallel_load('masses', '/nonexistent/ripl/path')
        # The loader's error is logged and the section stays unpopulated.
        assert masses.db.ame20 is None
        # The real path repopulates it.
        riplpy._parallel_load('masses', ripl_path)
        assert masses.db.ame20 is not None
        assert len(masses.db.ame20.data) > 0

    def test_quick_load_matches_serial_subset(self, ripl_path):
        """Threaded executor over multiple sections populates each in-process."""
        from concurrent.futures import ThreadPoolExecutor

        subset = ('masses', 'resonances', 'fission')
        with ThreadPoolExecutor(max_workers=len(subset)) as ex:
            for fut in [ex.submit(riplpy._parallel_load, s, ripl_path)
                        for s in subset]:
                fut.result()

        assert len(masses.db.ame20.data) > 0
        assert len(resonances.db.swave.data) > 0
        assert len(fission.db.bskg3_barriers.data) > 0


# =============================================================================
# API: Database shorthand/longhand aliases
# =============================================================================

class TestDatabaseAliases:
    """Shorthand/longhand aliases resolve to the same database, work through
    get_database/list_nuclei, and do not pollute list_databases.
    """

    def test_direct_attribute_aliases(self, ripl_path):
        masses.load(directory=ripl_path)
        fission.load(directory=ripl_path)
        import riplpy.levels as levels
        levels.load(directory=ripl_path)
        assert masses.db.frdm12 is masses.db.frdm2012
        assert masses.db.frdm95 is masses.db.frdm1995
        assert masses.db.ame2020 is masses.db.ame20
        assert fission.db.bskg3 is fission.db.bskg3_barriers
        assert fission.db.empirical is fission.db.empirical_barriers
        assert levels.db.ct is levels.db.constant_temperature

    def test_get_database_accepts_aliases(self, ripl_path):
        riplpy.set_path(ripl_path)
        masses.load(directory=ripl_path)
        import riplpy.levels as levels
        levels.load(directory=ripl_path)
        assert riplpy.get_database('masses.frdm12') is masses.db.frdm2012
        assert riplpy.get_database('levels.ct') is levels.db.constant_temperature

    def test_aliases_not_listed(self, ripl_path):
        masses.load(directory=ripl_path)
        listed = riplpy.list_databases('masses')
        assert 'frdm2012' in listed       # canonical present
        assert 'frdm12' not in listed     # alias not listed

    def test_unknown_database_still_errors(self, ripl_path):
        masses.load(directory=ripl_path)
        with pytest.raises(ValueError):
            riplpy.get_database('masses.does_not_exist')


# =============================================================================
# API: Query/Filter Methods
# =============================================================================

class TestFilterMethods:
    """Tests for filter/query methods."""

    @pytest.fixture
    def ame20_db(self, ripl_path):
        """Fixture that returns a loaded AME20 database."""
        return masses.ame20.load(directory=ripl_path)

    def test_filter_by_z(self, ame20_db):
        """Test filter by atomic number Z."""
        pb_isotopes = ame20_db.filter(Z=82)

        assert len(pb_isotopes.data) > 0
        # All should be Pb (Z=82)
        for n in pb_isotopes.data.keys():
            assert n.Z == 82

    def test_filter_by_a(self, ame20_db):
        """Test filter by mass number A."""
        isobars = ame20_db.filter(A=208)

        assert len(isobars.data) > 0
        # All should have A=208
        for n in isobars.data.keys():
            assert n.A == 208

    def test_filter_unknown_keyword_raises(self, ame20_db):
        """Test that a keyword which is not an entry attribute raises.

        Previously filter(func=...) or a typo such as filter(Zz=82) returned
        an empty database, which looks like a valid answer.
        """
        with pytest.raises(TypeError, match="func"):
            ame20_db.filter(func=lambda e: e.n.Z == 82)
        with pytest.raises(TypeError, match="Zz"):
            ame20_db.filter(Zz=82)

    def test_filter_by_entry_attribute(self, ame20_db):
        """Test that a real entry attribute is still accepted as a keyword."""
        first = next(iter(ame20_db.data.values()))
        matches = ame20_db.filter(Mexp=first.Mexp)
        assert len(matches.data) > 0

    def test_filter_by_predicate(self, ame20_db):
        """Test filter with custom predicate function."""
        # Filter for neutron-rich nuclei (N > Z)
        neutron_rich = ame20_db.filter(lambda e: e.n.N > e.n.Z)

        assert len(neutron_rich.data) > 0
        # All should have N > Z
        for n in neutron_rich.data.keys():
            assert n.N > n.Z

    def test_filter_chaining(self, ame20_db):
        """Test chaining multiple filter operations."""
        # Heavy neutron-rich nuclei
        result = ame20_db.filter(lambda e: e.n.A > 100).filter(lambda e: e.n.N > e.n.Z)

        assert len(result.data) > 0
        for n in result.data.keys():
            assert n.A > 100
            assert n.N > n.Z

    def test_filter_by_range(self, ame20_db):
        """Test filter_by_range method."""
        # Light nuclei (A <= 50)
        light = ame20_db.filter_by_range('A', max_val=50)

        assert len(light.data) > 0
        for n in light.data.keys():
            assert n.A <= 50

    def test_filter_by_range_min_max(self, ame20_db):
        """Test filter_by_range with both min and max."""
        # Medium mass nuclei (50 < A < 150)
        medium = ame20_db.filter_by_range('A', min_val=50, max_val=150)

        assert len(medium.data) > 0
        for n in medium.data.keys():
            assert 50 <= n.A <= 150

    def test_find_returns_entry(self, ame20_db):
        """Test find returns matching entry."""
        # Find Fe-56
        entry = ame20_db.find(lambda e: e.n.Z == 26 and e.n.A == 56)

        assert entry is not None
        assert entry.n.Z == 26
        assert entry.n.A == 56

    def test_find_returns_none_for_no_match(self, ame20_db):
        """Test find returns None when no match."""
        # Try to find impossible nucleus
        entry = ame20_db.find(lambda e: e.n.Z == 999)

        assert entry is None

    def test_count_with_predicate(self, ame20_db):
        """Test count with predicate."""
        heavy_count = ame20_db.count(lambda e: e.n.A > 200)

        assert heavy_count > 0
        assert isinstance(heavy_count, int)

    def test_count_with_kwargs(self, ame20_db):
        """Test count with keyword arguments."""
        pb_count = ame20_db.count(Z=82)

        assert pb_count > 0
        assert isinstance(pb_count, int)

    def test_len_support(self, ame20_db):
        """Test __len__ support."""
        length = len(ame20_db)

        assert length > 0
        assert length == len(ame20_db.data)

    def test_contains_support(self, ame20_db):
        """Test __contains__ support."""
        n = Nuclide(Z=82, A=208)

        assert n in ame20_db

        # Non-existent nucleus
        fake = Nuclide(Z=200, A=500)
        assert fake not in ame20_db


# =============================================================================
# Entry Metadata Tests
# =============================================================================

class TestEntryMetadata:
    """Tests for Entry class metadata features."""

    def test_entry_field_info_exists(self):
        """Test that Entry classes have _field_info metadata."""
        from riplpy.masses.ame20 import Entry

        assert hasattr(Entry, '_field_info')
        assert isinstance(Entry._field_info, dict)
        assert 'n' in Entry._field_info
        assert 'Mexp' in Entry._field_info

    def test_entry_field_info_method(self):
        """Test field_info() method."""
        from riplpy.masses.ame20 import Entry

        info = Entry.field_info()
        assert isinstance(info, dict)
        assert 'n' in info
        assert 'description' in info['n']

    def test_entry_summary(self, ripl_path):
        """Test Entry summary() method."""
        db = masses.ame20.load(directory=ripl_path)
        entry = db.get(Nuclide(Z=82, A=208))

        summary = entry.summary()

        assert isinstance(summary, str)
        assert '82' in summary or 'Pb' in summary

    def test_database_repr(self, ripl_path):
        """Test that Database has informative __repr__."""
        db = masses.ame20.load(directory=ripl_path)
        repr_str = repr(db)

        # Should include database info
        assert 'Database' in repr_str or 'database' in repr_str.lower()


# =============================================================================
# Integration Tests
# =============================================================================

class TestAPIIntegration:
    """Integration tests combining multiple API features."""

    def test_filter_and_iterate(self, ripl_path):
        """Test filtering and iterating over results."""
        db = masses.ame20.load(directory=ripl_path)

        # Filter Pb isotopes and check each entry
        pb = db.filter(Z=82)

        for n, entry in pb.data.items():
            assert n.Z == 82
            assert entry.n == n
            assert entry.Mexp is not None or entry.Err is not None

    def test_multiple_databases(self, ripl_path):
        """Test working with multiple databases."""
        from riplpy.exceptions import RiplFileNotFoundError
        ame = masses.ame20.load(directory=ripl_path)
        try:
            other = densities.egsm.load(directory=ripl_path)
        except (FileNotFoundError, RiplFileNotFoundError):
            pytest.skip("EGSM data file not present")

        # Find common nuclei
        ame_nuclei = set(ame.data.keys())
        other_nuclei = set(other.data.keys())
        common = ame_nuclei & other_nuclei

        assert len(common) > 0

    def test_nuclide_as_key(self, ripl_path):
        """Test that Nuclide objects work correctly as dictionary keys."""
        db = masses.ame20.load(directory=ripl_path)

        # Create equivalent Nuclide objects
        n1 = Nuclide(Z=82, A=208)
        n2 = Nuclide(Z=82, A=208)

        # Both should access the same entry
        entry1 = db.get(n1)
        entry2 = db.get(n2)

        assert entry1.Mexp == entry2.Mexp


# =============================================================================
# Models Enum Tests
# =============================================================================

class TestModelsEnum:
    """Tests for the Models enum constants."""

    def test_models_import(self):
        """Test that Models can be imported from riplpy."""
        from riplpy import Models
        assert hasattr(Models, 'Mass')
        assert hasattr(Models, 'Density')
        assert hasattr(Models, 'Fission')
        assert hasattr(Models, 'Wave')

    def test_mass_model_values(self):
        """Test MassModel enum values."""
        from riplpy import Models
        assert Models.Mass.AME20 == 'ame20'
        assert Models.Mass.FRDM12 == 'frdm12'
        assert Models.Mass.HFB27 == 'hfb27'

    def test_density_model_values(self):
        """Test DensityModel enum values."""
        from riplpy import Models
        assert Models.Density.BSFG == 'bsfg'
        assert Models.Density.CT == 'ct'

    def test_fission_model_values(self):
        """Test FissionModel enum values."""
        from riplpy import Models
        assert Models.Fission.EMPIRICAL == 'empirical'
        assert Models.Fission.HFB == 'hfb'

    def test_wave_values(self):
        """Test ResonanceWave enum values."""
        from riplpy import Models
        assert Models.Wave.S == 's'
        assert Models.Wave.P == 'p'

    def test_enum_usable_as_string(self):
        """Test that enum values work as strings in API calls."""
        from riplpy import Models
        # Enum values should equal their string values
        assert Models.Mass.AME20 == 'ame20'
        assert str(Models.Mass.AME20) == 'MassModel.AME20'


# =============================================================================
# Database Contains Method Tests
# =============================================================================

class TestDatabaseContains:
    """Tests for the contains() method on databases."""

    def test_contains_method_exists(self, ripl_path):
        """Test that contains() method exists on Database."""
        db = masses.ame20.load(directory=ripl_path)
        assert hasattr(db, 'contains')
        assert callable(db.contains)

    def test_contains_returns_true_for_existing(self, ripl_path):
        """Test contains() returns True for existing nucleus."""
        db = masses.ame20.load(directory=ripl_path)
        n = Nuclide(Z=82, A=208)
        assert db.contains(n) is True

    def test_contains_returns_false_for_missing(self, ripl_path):
        """Test contains() returns False for non-existent nucleus."""
        db = masses.ame20.load(directory=ripl_path)
        fake = Nuclide(Z=200, A=500)
        assert db.contains(fake) is False

    def test_contains_matches_in_operator(self, ripl_path):
        """Test contains() gives same result as 'in' operator."""
        db = masses.ame20.load(directory=ripl_path)
        n = Nuclide(Z=82, A=208)
        fake = Nuclide(Z=200, A=500)

        assert db.contains(n) == (n in db)
        assert db.contains(fake) == (fake in db)


# =============================================================================
# Database Nuclei Property Tests
# =============================================================================

class TestDatabaseNucleiProperty:
    """Tests for the nuclei property on NuclideDatabase."""

    def test_nuclei_property_exists(self, ripl_path):
        """Test that nuclei property exists on NuclideDatabase."""
        db = masses.ame20.load(directory=ripl_path)
        assert hasattr(db, 'nuclei')

    def test_nuclei_returns_list(self, ripl_path):
        """Test nuclei returns a list."""
        db = masses.ame20.load(directory=ripl_path)
        nuclei = db.nuclei
        assert isinstance(nuclei, list)
        assert len(nuclei) > 0

    def test_nuclei_matches_data_keys(self, ripl_path):
        """Test nuclei matches data.keys()."""
        db = masses.ame20.load(directory=ripl_path)
        assert db.nuclei == list(db.data.keys())

    def test_nuclei_contains_nuclide_objects(self, ripl_path):
        """Test nuclei contains Nuclide objects."""
        db = masses.ame20.load(directory=ripl_path)
        for n in db.nuclei[:10]:  # Check first 10
            assert hasattr(n, 'Z')
            assert hasattr(n, 'A')


# =============================================================================
# Batch Operations Tests
# =============================================================================

@pytest.mark.parametrize('getter', [
    riplpy.get_masses, riplpy.get_mass_entries, riplpy.get_level_densities,
    riplpy.get_gdrs, riplpy.get_resonances, riplpy.get_fission_barriers])
@pytest.mark.parametrize('single', [
    (82, 208), [82, 208], ('Pb', 208), 'Pb-208', 82208, {'Z': 82, 'A': 208},
    Nuclide(Z=82, A=208)], ids=str)
def test_batch_functions_refuse_a_single_nuclide(getter, single):
    """(82, 208) was read as the codes 82 and 208, so skip_missing gave {}."""
    with pytest.raises(ValueError, match=r'list of nuclides'):
        getter(single, skip_missing=True)


def test_batch_functions_accept_two_za_codes(ripl_path):
    masses.load(directory=ripl_path)
    assert list(riplpy.get_masses([82208, 82206])) == [Nuclide(Z=82, A=208), Nuclide(Z=82, A=206)]
    assert list(riplpy.get_masses(('Pb-208', 82206))) == [Nuclide(Z=82, A=208), Nuclide(Z=82, A=206)]
    assert list(riplpy.get_masses([1, 1001])) == [Nuclide(Z=0, A=1), Nuclide(Z=1, A=1)]
    assert riplpy.get_masses([]) == {}
    assert list(riplpy.get_masses({Nuclide(Z=82, A=208): 'doubly magic'})) == [Nuclide(Z=82, A=208)]


class TestBatchOperations:
    """Tests for batch operation functions."""

    def test_get_masses_with_nuclides(self, ripl_path):
        """Test get_masses with Nuclide objects."""
        masses.load(directory=ripl_path)

        nuclei = [Nuclide(Z=82, A=208), Nuclide(Z=82, A=206), Nuclide(Z=82, A=204)]
        result = riplpy.get_masses(nuclei, model='ame20')

        assert len(result) == 3
        assert Nuclide(Z=82, A=208) in result
        assert isinstance(result[Nuclide(Z=82, A=208)], float)

    def test_get_masses_with_tuples(self, ripl_path):
        """Test get_masses with (Z, A) tuples."""
        masses.load(directory=ripl_path)

        nuclei = [(82, 208), (82, 206), (82, 204)]
        result = riplpy.get_masses(nuclei, model='ame20')

        assert len(result) == 3
        # Results should be keyed by Nuclide objects
        assert Nuclide(Z=82, A=208) in result

    def test_get_masses_with_lists(self, ripl_path):
        """Test get_masses with [Z, A] lists."""
        masses.load(directory=ripl_path)

        nuclei = [[82, 208], [82, 206]]
        result = riplpy.get_masses(nuclei, model='ame20')

        assert len(result) == 2

    def test_get_masses_mixed_input(self, ripl_path):
        """Test get_masses with mixed input types."""
        masses.load(directory=ripl_path)

        nuclei = [Nuclide(Z=82, A=208), (82, 206), [82, 204], '208-Pb',
                  82206, ('Pb', 204), ZNTuple(82, 126), {'sym': 'Pb', 'N': 124}]
        result = riplpy.get_masses(nuclei, model='ame20')

        assert len(result) == 3
        assert result[Nuclide(Z=82, A=208)] == riplpy.get_mass('208-Pb')

    def test_get_masses_skip_missing(self, ripl_path):
        """Test get_masses with skip_missing=True."""
        masses.load(directory=ripl_path)

        # Include a nucleus that doesn't exist in AME (Z=118 is valid element but A=500 not in database)
        nuclei = [(82, 208), (118, 500)]  # 118, 500 doesn't exist in database
        result = riplpy.get_masses(nuclei, model='ame20', skip_missing=True)

        # Should only have the valid one
        assert len(result) == 1
        assert Nuclide(Z=82, A=208) in result

    def test_get_masses_raises_for_missing(self, ripl_path):
        """Test get_masses raises error for missing nuclei by default."""
        masses.load(directory=ripl_path)
        from riplpy.exceptions import NucleusNotFoundError

        nuclei = [(82, 208), (118, 500)]  # 118, 500 doesn't exist in database

        with pytest.raises(NucleusNotFoundError):
            riplpy.get_masses(nuclei, model='ame20')

    def test_get_masses_invalid_model(self, ripl_path):
        """Test get_masses with invalid model."""
        masses.load(directory=ripl_path)

        with pytest.raises(ValueError, match="Unknown mass model"):
            riplpy.get_masses([(82, 208)], model='invalid')

    def test_get_mass_entries_batch(self, ripl_path):
        """Test get_mass_entries returns full entry objects."""
        masses.load(directory=ripl_path)

        nuclei = [(82, 208), (82, 206)]
        result = riplpy.get_mass_entries(nuclei, model='ame20')

        assert len(result) == 2
        # Check that we get full entry objects
        entry = result[Nuclide(Z=82, A=208)]
        assert hasattr(entry, 'Mexp')
        assert hasattr(entry, 'Err')

    def test_get_level_densities_batch(self, ripl_path):
        """Test get_level_densities batch operation."""
        densities.load(directory=ripl_path)

        # Prefer BSFG when available; otherwise fall back to EGSM (which is
        # shipped in the github RIPL-4 release).
        if densities.db.bsfg is not None:
            model = 'bsfg'
            nuclei = [(11, 24), (12, 26)]
        elif densities.db.egsm is not None:
            model = 'egsm'
            nuclei = [(26, 56), (50, 120)]
        else:
            pytest.skip("No level density database available in this layout")

        result = riplpy.get_level_densities(nuclei, model=model, skip_missing=True)

        # At least one should be found
        assert len(result) >= 1

    def test_get_gdrs_batch(self, ripl_path):
        """Test get_gdrs batch operation."""
        gamma.load(directory=ripl_path)

        nuclei = [(82, 208)]
        result = riplpy.get_gdrs(nuclei, skip_missing=True)

        if len(result) > 0:
            entry = list(result.values())[0]
            assert hasattr(entry, 'E1')

    def test_get_fission_barriers_batch(self, ripl_path):
        """Test get_fission_barriers batch operation."""
        fission.load(directory=ripl_path)

        nuclei = [(92, 235), (92, 238)]
        result = riplpy.get_fission_barriers(nuclei, model='empirical', skip_missing=True)

        # Results depend on what's in database
        assert isinstance(result, dict)

    def test_batch_empty_list(self, ripl_path):
        """Test batch operations with empty list."""
        masses.load(directory=ripl_path)

        result = riplpy.get_masses([], model='ame20')
        assert result == {}

    def test_batch_preserves_order(self, ripl_path):
        """Test that batch results are keyed correctly."""
        masses.load(directory=ripl_path)

        nuclei = [(26, 56), (28, 58), (82, 208)]
        result = riplpy.get_masses(nuclei, model='ame20')

        # All nuclei should be in result
        for z, a in nuclei:
            assert Nuclide(Z=z, A=a) in result


# =============================================================================
# Optical Model Potential Tests
# =============================================================================

class TestOpticalConvenienceFunctions:
    """Tests for optical model convenience functions."""

    def test_optical_in_sections(self):
        """Test that optical is in the sections tuple."""
        assert 'optical' in riplpy.sections

    def test_list_sections_includes_optical(self):
        """Test list_sections includes optical."""
        sections = riplpy.list_sections()
        assert 'optical' in sections

    def test_get_omp(self, ripl_path):
        """Test get_omp returns potential by reference number."""
        riplpy.optical.load(directory=ripl_path)

        pot = riplpy.get_omp(2405)

        assert pot is not None
        assert pot.projectile == 'n'
        assert hasattr(pot, 'header')
        assert hasattr(pot, 'components')

    def test_get_omp_invalid_raises_keyerror(self, ripl_path):
        """Test get_omp raises KeyError for invalid iref."""
        riplpy.optical.load(directory=ripl_path)

        with pytest.raises(KeyError):
            riplpy.get_omp(999999)

    def test_list_omps(self, ripl_path):
        """Test list_omps returns all potential reference numbers."""
        riplpy.optical.load(directory=ripl_path)

        irefs = riplpy.list_omps()

        assert isinstance(irefs, list)
        assert len(irefs) == 587  # Total potentials in database
        assert all(isinstance(i, int) for i in irefs)

    def test_list_omps_by_projectile(self, ripl_path):
        """Test list_omps with projectile filter."""
        riplpy.optical.load(directory=ripl_path)

        neutron_irefs = riplpy.list_omps(projectile='n')
        proton_irefs = riplpy.list_omps(projectile='p')

        assert len(neutron_irefs) > 0
        assert len(proton_irefs) > 0
        assert len(neutron_irefs) > len(proton_irefs)  # More neutron potentials

    def test_find_omp_basic(self, ripl_path):
        """Test find_omp returns potentials for a reaction."""
        riplpy.optical.load(directory=ripl_path)

        pots = riplpy.find_omp('n', 82, 208)

        assert isinstance(pots, list)
        assert len(pots) > 0
        # All should be for neutrons on Pb
        for pot in pots:
            assert pot.projectile == 'n'

    def test_find_omp_with_energy(self, ripl_path):
        """Test find_omp with energy filter."""
        riplpy.optical.load(directory=ripl_path)

        pots_all = riplpy.find_omp('n', 82, 208)
        pots_14MeV = riplpy.find_omp('n', 82, 208, E=14.0)

        # Energy filter should reduce results
        assert len(pots_14MeV) <= len(pots_all)
        assert len(pots_14MeV) > 0

    def test_get_deformation(self, ripl_path):
        """Test get_deformation returns deformation entry."""
        riplpy.optical.load(directory=ripl_path)

        # Pu-239 has a deformation entry
        deform = riplpy.get_deformation(94, 239)

        assert deform is not None
        assert hasattr(deform, 'beta')
        assert hasattr(deform, 'L')
        assert deform.Z == 94
        assert deform.A == 239

    def test_get_deformation_invalid_raises_keyerror(self, ripl_path):
        """Test get_deformation raises KeyError for missing entry."""
        riplpy.optical.load(directory=ripl_path)

        with pytest.raises(KeyError):
            riplpy.get_deformation(1, 1)  # No deformation for H-1

    def test_get_omp_reference(self, ripl_path):
        """Test get_omp_reference returns reference."""
        riplpy.optical.load(directory=ripl_path)

        ref = riplpy.get_omp_reference(100)

        assert ref is not None
        assert hasattr(ref, 'citation')
        assert hasattr(ref, 'ref_num')
        assert ref.ref_num == 100
        assert len(ref.citation) > 0

    def test_get_omp_reference_invalid_raises_keyerror(self, ripl_path):
        """Test get_omp_reference raises KeyError for invalid ref."""
        riplpy.optical.load(directory=ripl_path)

        with pytest.raises(KeyError):
            riplpy.get_omp_reference(999999)

    def test_optical_load_via_riplpy_load(self, ripl_path):
        """Test that riplpy.load() also loads optical."""
        riplpy.load(directory=ripl_path)

        # Optical should be loaded
        assert riplpy.optical.db.potentials is not None
        assert len(riplpy.optical.db.potentials.data) > 0


class TestGdrModels:
    """Tests for the model argument of get_gdr / get_gdrs.

    RIPL-4 does not ship the RIPL-3 theoretical GDR table, so before the
    model argument get_gdr raised NucleusNotFoundError for every nucleus.
    Reference values are the Pb-208 rows of the RIPL-4 files:
      gdr-parameters_exp&systematics_smlo.dat  E1 13.34  W1 3.64  In 1
      gdr_parameters_recommended_exp_smlo.dat  Er1 13.34 Wr1 3.64
    """

    @pytest.fixture(autouse=True)
    def _load_gamma(self, ripl_path):
        gamma.load(directory=ripl_path)

    def test_auto_falls_back_to_smlo_systematics(self):
        """Without the theory table, the default reads the SMLO systematics."""
        if len(gamma.db.theory_gdr) > 0:
            pytest.skip("Theoretical GDR table present; auto uses it")
        entry = riplpy.get_gdr(82, 208)
        assert entry is gamma.db.experiment_systematics_smlo.get(Nuclide(Z=82, A=208))
        assert entry.E1 == pytest.approx(13.34)
        assert entry.W1 == pytest.approx(3.64)
        assert entry.In == 1

    def test_systematics_covers_unmeasured_nuclei(self):
        """Fe-56 has no recommended fit, but has a systematics value (In=0)."""
        entry = riplpy.get_gdr(26, 56, model='smlo')
        assert entry.In == 0
        with pytest.raises(KeyError):
            riplpy.get_gdr(26, 56, model='exp_smlo')

    def test_explicit_models(self):
        """Each named model reads its own table."""
        assert riplpy.get_gdr(82, 208, model='exp_smlo').Er1 == pytest.approx(13.34)
        assert riplpy.get_gdr(82, 208, model='slo') is \
            gamma.db.experiment_systematics_slo.get(Nuclide(Z=82, A=208))
        assert riplpy.get_gdr(82, 208, model='exp_slo') is \
            gamma.db.experiment_slo.get(Nuclide(Z=82, A=208))

    def test_theory_absent_says_so(self):
        """Asking for the theory table on RIPL-4 names the missing table."""
        if len(gamma.db.theory_gdr) > 0:
            pytest.skip("Theoretical GDR table present")
        with pytest.raises(KeyError, match="theory"):
            riplpy.get_gdr(82, 208, model='theory')

    def test_unknown_model_raises(self):
        with pytest.raises(ValueError, match="smlo"):
            riplpy.get_gdr(82, 208, model='smo')

    def test_get_gdrs_uses_model(self):
        """The batch getter takes the same model argument."""
        result = riplpy.get_gdrs([(82, 208), (26, 56)], model='smlo')
        assert len(result) == 2
        result = riplpy.get_gdrs([(82, 208), (26, 56)], model='exp_smlo',
                                 skip_missing=True)
        assert list(result) == [Nuclide(Z=82, A=208)]

    def test_models_enum(self):
        """Models.Gdr values are accepted as model names."""
        from riplpy import Models
        assert riplpy.get_gdr(82, 208, model=Models.Gdr.SMLO).E1 == pytest.approx(13.34)


@pytest.mark.parametrize('section', riplpy.sections)
def test_loading_a_mistyped_directory_fails(section):
    """An absent table is tolerated; an absent directory is a typing error."""
    with pytest.raises(FileNotFoundError, match='/nonexistent/ripl'):
        getattr(riplpy, section).load('/nonexistent/ripl')


def test_top_level_load_of_a_mistyped_directory_fails():
    with pytest.raises(FileNotFoundError, match='/nonexistent/ripl'):
        riplpy.load('/nonexistent/ripl')


def test_discrete_level_functions_refuse_a_mistyped_directory():
    with pytest.raises(FileNotFoundError, match='/nonexistent/ripl'):
        riplpy.levels.discrete.load_all('/nonexistent/ripl')


def test_normalization_factor_is_found_by_nuclide(ripl_path, monkeypatch):
    """The EGSM normalization table has one factor per element."""
    from riplpy.exceptions import NucleusNotFoundError

    db = riplpy.densities.egsm_norm.load(directory=ripl_path)
    monkeypatch.setattr(riplpy.densities.db, 'egsm_norm', db, raising=False)
    iron = riplpy.get_level_density('Fe-57', model='egsm_norm')
    assert (iron.Z, iron.factor) == (26, db.get(riplpy.Element(Z=26)).factor)
    found = riplpy.get_level_densities(['Fe-57', 'Fe-58'], model='egsm_norm')
    assert [entry is iron for entry in found.values()] == [True, True]
    with pytest.raises(NucleusNotFoundError):
        riplpy.get_level_density(2, 4, model='egsm_norm')
    assert riplpy.get_level_densities([(2, 4)], model='egsm_norm', skip_missing=True) == {}


def test_batch_gdr_options_are_keywords():
    """The other batch functions take (nuclei, model, skip_missing). A
    positional second argument here would be read as skip_missing."""
    with pytest.raises(TypeError):
        riplpy.get_gdrs([(82, 208)], 'exp_smlo')


class TestSuperheavyNuclides:
    """RIPL-4 tabulates model masses and GDR systematics beyond oganesson (Z = 118)."""

    @staticmethod
    def _rows(*parts):
        """Read Z and A of the superheavy rows directly from a source file."""
        with open(os.path.join(*parts), encoding='utf-8', errors='replace') as fp:
            keys = [(int(line[:4]), int(line[4:8])) for line in fp if line[:8].replace(' ', '').isdigit()]
        return [key for key in keys if key[0] > 118]

    @pytest.mark.parametrize('model, dataset, filename, rows', [
        ('frdm12', 'masses.frdm2012', 'mass-frdm12.dat', 516),
        ('hfb27', 'masses.hfb27', 'mass-hfb27.dat', 751),
        ('ws4', 'masses.ws4', 'mass-ws4.dat', 708),
    ])
    def test_every_superheavy_mass_is_available(self, ripl_path, model, dataset, filename, rows):
        keys = self._rows(ripl_path, 'masses', filename)
        assert len(keys) == rows
        riplpy.masses.load(ripl_path)
        table = riplpy.get_database(dataset.split('.')[1], section='masses')
        expected = {Nuclide(Z=Z, A=A): table.get(Nuclide(Z=Z, A=A)).Mth for Z, A in keys}
        assert all(value is not None for value in expected.values())
        assert {n: riplpy.get_mass(n, model=model) for n in expected} == expected
        assert riplpy.get_masses(keys, model=model) == expected

        library = riplpy.RiplLibrary.open(ripl_path)
        Z, A = keys[0]
        page = library.query(dataset, Z=Z, A=A)
        assert page['records'][0]['Mth'] == expected[Nuclide(Z=Z, A=A)]
        assert library.query(dataset, nuclide=f'{Nuclide(Z=Z, A=A).element_symbol}-{A}') == page

    def test_superheavy_gdr_parameters_are_available(self, ripl_path):
        riplpy.gamma.load(ripl_path)
        entry = riplpy.get_gdr('Ubn-300')
        assert (entry.n.Z, entry.n.A) == (120, 300)

    def test_superheavy_chain_can_be_compared(self, ripl_path):
        from riplpy.analysis import compare_chain
        library = riplpy.RiplLibrary.open(ripl_path)
        result = compare_chain(library, 'masses.frdm2012', 'masses.frdm2012', element='Ubn')
        assert result.recipe['Z'] == 120 and len(result.rows) == 53


class TestOpticalLookups:
    """Optical functions take the same nuclides and give the same errors as the others."""

    @pytest.mark.parametrize('call', [
        lambda: riplpy.get_omp(2405), lambda: riplpy.list_omps(), lambda: riplpy.find_omp('n', 82, 208),
        lambda: riplpy.get_deformation(6, 12), lambda: riplpy.get_deformations(6, 12),
        lambda: riplpy.get_omp_reference(99)])
    def test_lookup_before_loading(self, monkeypatch, call):
        from riplpy.db import _DbAccessor
        from riplpy.exceptions import RiplFileNotFoundError
        monkeypatch.setattr(riplpy.optical, 'db', _DbAccessor())
        with pytest.raises(RiplFileNotFoundError, match=r'riplpy\.optical\.load'):
            call()

    def test_element_symbols(self, ripl_path):
        riplpy.optical.load(directory=ripl_path)
        assert len(riplpy.find_omp('n', 'Pb', 208)) == len(riplpy.find_omp('n', 82, 208)) == 18
        assert riplpy.get_deformations('C', 12) == riplpy.get_deformations(6, 12) != []
        assert riplpy.get_deformation('Pu', 239).beta == 0.369903

    def test_missing_level_lists_the_levels_of_the_nuclide(self, ripl_path):
        riplpy.optical.load(directory=ripl_path)
        with pytest.raises(KeyError, match=r'C-12.*4\.4\d* MeV \(L=2\)'):
            riplpy.get_deformation(6, 12)

    def test_records_of_the_revised_alpha_table(self, ripl_path):
        riplpy.optical.load(directory=ripl_path)
        records = riplpy.to_records('optical.rop2013')
        assert len(records) == 79 and {'Z', 'A', 'E'} <= set(records[0])
