# -*- coding: utf-8 -*-
"""Tests for the RIPLpy core functionality.

Tests the core collections (Nucleus, Nuclide, Element) and overall API.
"""

import os
import pytest

import riplpy
from riplpy.collections import Nucleus, Nuclide, Element, IsomericNucleus
from riplpy.elements import Elements, ZtoSym, SymtoZ


class TestNucleus:
    """Tests for the Nucleus class."""

    def test_create_by_z_n(self):
        """Test creating nucleus by Z and N."""
        n = Nucleus(Z=82, N=126)
        assert n.Z == 82
        assert n.N == 126
        assert n.A == 208

    def test_create_default(self):
        """Test creating default placeholder nucleus."""
        n = Nucleus()
        assert n.Z is None
        assert n.N is None


class TestNuclide:
    """Tests for the Nuclide class."""

    @pytest.mark.parametrize('counts', [
        {'Z': 28.9, 'A': 62}, {'Z': 28, 'A': 62.9}, {'Z': 28, 'N': 34.1},
    ])
    def test_constructor_rejects_fractional_counts(self, counts):
        with pytest.raises(ValueError, match='must be an integer'):
            Nuclide(**counts)

    def test_create_by_z_a(self):
        """Test creating nuclide by Z and A."""
        n = Nuclide(Z=82, A=208)
        assert n.Z == 82
        assert n.A == 208
        assert n.N == 126

    def test_create_by_z_n(self):
        """Test creating nuclide by Z and N."""
        n = Nuclide(Z=82, N=126)
        assert n.Z == 82
        assert n.N == 126
        assert n.A == 208

    def test_element_symbol(self):
        """Test getting element symbol."""
        n = Nuclide(Z=82, A=208)
        assert n.element_symbol == "Pb"

    def test_equality(self):
        """Test nuclide equality."""
        n1 = Nuclide(Z=82, A=208)
        n2 = Nuclide(Z=82, A=208)
        assert n1 == n2

    def test_hash(self):
        """Test nuclide hashing (for use as dict key)."""
        n1 = Nuclide(Z=82, A=208)
        n2 = Nuclide(Z=82, A=208)
        d = {n1: "test"}
        assert d[n2] == "test"

    def test_isomer_identity_is_symmetric_and_hash_consistent(self):
        ground = Nuclide(Z=82, A=208)
        iso0 = IsomericNucleus(Z=82, N=126, m=0)
        iso2 = IsomericNucleus(Z=82, N=126, m=2)
        assert ground == iso0 and iso0 == ground
        assert hash(ground) == hash(iso0)
        assert ground != iso2 and iso2 != ground
        nucleus = Nucleus(Z=82, N=126)
        assert nucleus == iso0 and iso0 == nucleus
        assert nucleus != iso2 and iso2 != nucleus
        assert iso0 != iso2 and iso2 != iso0
        assert {ground: 'ground', iso2: 'excited'}[nucleus] == 'ground'

    def test_nucleus_comparison_with_unrelated_types(self):
        assert (Nuclide(Z=82, A=208) == object()) is False
        assert (Element(Z=82) == 82) is False

    def test_out_of_range_z_does_not_crash_formatting(self):
        """str()/repr of a Nuclide with no element symbol must not crash.

        Regression: formatting used self.element_symbol unguarded, so any
        Z > 118 raised a confusing bare KeyError from inside repr -- which in
        turn corrupted error messages of any caller that f-string-formatted
        the nuclide (e.g. NucleusNotFoundError construction in db.get).
        """
        from riplpy.exceptions import ElementNotFoundError
        n = Nuclide(Z=200, A=400)
        # str/repr must not raise
        s = str(n); r = repr(n)
        assert '200' in s and 'symbol' not in s
        assert '200' in r
        # element_symbol/name now raise ElementNotFoundError, not bare KeyError
        with pytest.raises(ElementNotFoundError):
            n.element_symbol
        with pytest.raises(ElementNotFoundError):
            n.element_name


class TestElement:
    """Tests for the Element class."""

    def test_create_by_z(self):
        """Test creating element by atomic number."""
        e = Element(Z=82)
        assert e.Z == 82
        assert e.symbol == "Pb"

    def test_create_by_symbol(self):
        """Test creating element by symbol."""
        e = Element(symbol="Pb")
        assert e.Z == 82
        assert e.symbol == "Pb"


class TestElementMappings:
    """Tests for element symbol/Z mappings."""

    def test_z_to_sym(self):
        """Test Z to symbol mapping."""
        assert ZtoSym[82] == "Pb"
        assert ZtoSym[26] == "Fe"
        assert ZtoSym[1] == "H"

    def test_sym_to_z(self):
        """Test symbol to Z mapping."""
        assert SymtoZ["Pb"] == 82
        assert SymtoZ["Fe"] == 26
        assert SymtoZ["H"] == 1

    def test_elements_class(self):
        """Test Elements class methods."""
        assert Elements.symbol(82) == "Pb"
        assert Elements.name(82) == "Lead"

    @pytest.mark.parametrize('z', range(119, 141))
    def test_unnamed_elements_use_systematic_names(self, z):
        """IUPAC builds these names from one root per digit, e.g. 119 is ununennium, Uue."""
        roots = ('nil', 'un', 'bi', 'tri', 'quad', 'pent', 'hex', 'sept', 'oct', 'enn')
        digits = [roots[int(digit)] for digit in str(z)]
        name = (''.join(digits) + 'ium').replace('nnn', 'nn').replace('iium', 'ium').capitalize()
        symbol = ''.join(root[0] for root in digits).capitalize()
        assert (Elements.name(z), Elements.symbol(z)) == (name, symbol)
        assert Elements.element(name) == Elements.element(symbol) == z

    @pytest.mark.parametrize('selector', [
        'Uue-300', '300Uue', 'ununennium-300', 119300, '119300', (119, 300), ('Uue', 300),
        {'Z': 119, 'N': 181}, {'sym': 'Uue', 'A': 300}, Nuclide(Z=119, A=300),
    ])
    def test_selectors_accept_unnamed_elements(self, selector):
        assert Nuclide.parse(selector) == Nuclide(Z=119, A=300)

    def test_selectors_reject_numbers_without_an_element(self):
        with pytest.raises(ValueError, match='proton number'):
            Nuclide.parse((141, 400))


class TestRIPLpyLoad:
    """Tests for the main RIPLpy load functionality."""

    def test_load_all_sections(self, ripl_path):
        """Test loading all RIPL sections at once."""
        riplpy.load(directory=ripl_path)

        # Check that databases are accessible
        assert riplpy.masses.db is not None
        assert riplpy.densities.db is not None
        assert riplpy.fission.db is not None
        assert riplpy.gamma.db is not None
        assert riplpy.levels.db is not None
        assert riplpy.resonances.db is not None

    def test_in_ripl_function(self, ripl_path):
        """Test the in_ripl helper function."""
        riplpy.load(directory=ripl_path)

        # Pb-208 should be in RIPL
        n = Nuclide(Z=82, A=208)
        assert riplpy.in_ripl(n) == True

    def test_in_sections_function(self, ripl_path):
        """Test the in_sections helper function."""
        riplpy.load(directory=ripl_path)

        # Common nucleus should be in multiple sections
        n = Nuclide(Z=26, A=56)  # Fe-56
        sections = riplpy.in_sections(n)
        assert len(sections) > 0

    def test_in_dbs_function(self, ripl_path):
        """Test the in_dbs helper function."""
        riplpy.load(directory=ripl_path)

        # Common nucleus should be in multiple databases
        n = Nuclide(Z=26, A=56)  # Fe-56
        dbs = riplpy.in_dbs(n)
        assert len(dbs) > 0
        # Each entry should be a tuple (section, db_name)
        for section, db_name in dbs:
            assert section in riplpy.sections


class TestVersion:
    """Tests for version information."""

    def test_version_defined(self):
        """Test that version is defined."""
        assert hasattr(riplpy, "__version__")
        assert riplpy.__version__ is not None


@pytest.mark.parametrize('fields', [
    {'Z': 82, 'N': 126, 'A': 200}, {'sym': 'Pb', 'Z': 81, 'A': 208},
    {'symbol': 'Pb', 'Z': 81, 'N': 126}, {'name': 'Lead', 'N': 126, 'A': 200}])
def test_contradictory_nuclide_fields_are_refused(fields):
    """Nuclide(Z=82, N=126, A=200) was accepted as Pb-200."""
    with pytest.raises(ValueError, match='[Cc]ontradict'):
        Nuclide(**fields)


def test_redundant_nuclide_fields_that_agree_are_accepted():
    lead = Nuclide(Z=82, A=208)
    assert Nuclide(Z=82, N=126, A=208) == Nuclide(sym='Pb', Z=82, N=126) == lead
    assert Nuclide(name='Lead', sym='Pb', N=126, A=208) == lead


class TestInputForms:
    """Inputs that returned a wrong or empty answer without a word."""

    def test_numpy_integers_are_accepted_in_every_selector(self):
        numpy = pytest.importorskip('numpy')
        Z, A = numpy.int64(82), numpy.int64(208)
        lead = Nuclide(Z=82, A=208)
        for selector in ((Z, A), {'Z': Z, 'A': A}, {'Z': Z, 'N': A - Z}, numpy.int64(82208)):
            nucleus = Nuclide.parse(selector)
            assert nucleus == lead
            assert type(nucleus.Z) is int and type(nucleus.A) is int
        with pytest.raises(ValueError):
            Nuclide.parse((True, 1))

    @pytest.mark.parametrize('value', [26.9, True])
    def test_element_rejects_a_number_that_is_not_an_integer(self, value):
        with pytest.raises(ValueError, match='Z must be an integer'):
            riplpy.Element(Z=value)

    def test_membership_accepts_the_selectors_of_the_getters(self, monkeypatch):
        from riplpy.masses import ame20
        lead = Nuclide(Z=82, A=208)
        db = ame20.Database()
        db.insert(lead, ame20.Entry(n=lead))
        accessor = riplpy.db._DbAccessor()
        accessor.ame20 = db
        monkeypatch.setattr(riplpy, 'sections', ('masses',))
        monkeypatch.setattr(riplpy.masses, 'db', accessor)
        for selector in (lead, 'Pb-208', (82, 208), 82208, 'Pb'):
            assert riplpy.in_ripl(selector)
            assert riplpy.in_sections(selector) == ['masses']
            assert riplpy.in_dbs(selector) == [('masses', 'ame20')]
        assert not riplpy.in_ripl('Pb-206')
        with pytest.raises(ValueError):
            riplpy.in_ripl(None)

    @pytest.mark.parametrize('selector', ['Pb-208', '208Pb', (82, 208), 82208, {'Z': 82, 'N': 126}])
    def test_a_table_accepts_the_selectors_of_the_getters(self, selector):
        from riplpy.fission import bskg3
        from riplpy.masses import ame20
        from riplpy.resonances import swave
        lead = Nuclide(Z=82, A=208)
        for module in (ame20, bskg3, swave):
            db = module.Database()
            db.set(selector, entry := module.Entry(n=lead))
            assert list(db.data) == [lead]
            assert db.get(selector) is db.get(lead) is entry
            assert selector in db and db.contains(selector)
            assert 'Pb-206' not in db
            with pytest.raises(riplpy.exceptions.NucleusNotFoundError):
                db.get('Pb-206')
            if hasattr(db, 'fits'):
                assert db.get_fits(selector) == [entry]
            db.remove(selector)
            assert not db.data
            with pytest.raises(ValueError):
                db.get('lead')

    @pytest.mark.parametrize('selector', ['Fe', 'iron', 26])
    def test_the_table_by_element_accepts_names_and_numbers(self, selector):
        from riplpy.densities import egsm_norm
        db = egsm_norm.Database()
        iron = riplpy.Element(Z=26)
        db.data[iron] = entry = object()
        assert db.get(selector) is entry and selector in db
        assert 'Co' not in db

    def test_filter_rejects_values_that_can_match_nothing(self):
        from riplpy.masses import ame20
        lead = Nuclide(Z=82, A=208)
        db = ame20.Database()
        db.insert(lead, ame20.Entry(n=lead))
        for call in (lambda: db.filter(82), lambda: db.filter(Z='82'), lambda: db.filter(Z=[82])):
            with pytest.raises(TypeError):
                call()
        assert len(db.filter(Z=82)) == len(db.filter(Z=lambda Z: Z > 80)) == 1


def test_home_folder_is_expanded_in_the_configured_path(monkeypatch, tmp_path):
    from riplpy import config
    (tmp_path / 'data').mkdir()
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.setenv('USERPROFILE', str(tmp_path))
    monkeypatch.setattr(config, '_ripl_path_override', None)
    monkeypatch.setattr(config, '_CONFIG_FILE', str(tmp_path / 'riplpyrc'))
    monkeypatch.setenv('RIPL_LOCATION', '~/data')
    assert config._resolve_ripl_path() == str(tmp_path / 'data')
    monkeypatch.delenv('RIPL_LOCATION')
    for text in ('RIPL_PATH = ~/data\n', '~/data\n'):
        (tmp_path / 'riplpyrc').write_text(text)
        assert config._resolve_ripl_path() == str(tmp_path / 'data')
