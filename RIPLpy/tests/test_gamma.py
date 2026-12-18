# -*- coding: utf-8 -*-
"""Tests for the RIPLpy gamma module.

Tests the reading and writing of gamma-ray strength function data from RIPL-4.
"""

import os
import pytest
from pathlib import Path

import riplpy.gamma as gamma
from riplpy.collections import Nuclide


def test_legacy_strength_writer_preserves_source_significant_digits(tmp_path):
    source = tmp_path / 'source.dat'
    source.write_text(' Z=   8 A=  17 O\n  U[MeV]  fE1[mb/MeV]\n    0.200   1.484E-05\n')
    db = gamma.gsf.Database()
    db.load(str(source))

    saved = tmp_path / 'saved.dat'
    db.save(str(saved))
    assert gamma.gsf.read_ascii_file(str(saved)) == gamma.gsf.read_ascii_file(str(source))


def test_saved_strength_states_the_unit_of_its_values(tmp_path):
    """The D1M tables are in MeV^-3, the RIPL-3 tables in mb/MeV."""
    table = tmp_path / 'ripl4/gamma/d1m/z026_e1'
    table.parent.mkdir(parents=True)
    table.write_text(' Z=  26 A=  56 E1 PSF in MeV-3\n    E[MeV]   U=000MeV\n     1.000   2.000E-08\n')
    db = gamma.gsf.load_all(directory=str(tmp_path / 'ripl4'))
    iron = Nuclide(Z=26, A=56)
    assert db.data[iron]['fE1_unit'] == 'MeV^-3'

    saved = tmp_path / 'saved.dat'
    db.filter(lambda entry: True).save(str(saved))
    assert 'fE1[MeV^-3]' in saved.read_text()
    again = gamma.gsf.Database()
    again.load(str(saved))
    assert (again.data[iron]['fE1'], again.data[iron]['fE1_unit']) == ([2e-8], 'MeV^-3')

    legacy = tmp_path / 'z008.dat'
    legacy.write_text(' Z=   8 A=  17 O\n  U[MeV]  fE1[mb/MeV]\n    0.200   1.484E-05\n')
    old = gamma.gsf.Database()
    old.load(str(legacy))
    old.save(str(saved))
    assert 'fE1[mb/MeV]' in saved.read_text()


def test_saving_one_file_per_nuclide_creates_the_directory(tmp_path):
    source = tmp_path / 'source.dat'
    source.write_text(' Z=   8 A=  17 O\n  U[MeV]  fE1[mb/MeV]\n    0.200   1.484E-05\n')
    db = gamma.gsf.Database()
    db.load(str(source))
    db.save_entries_by_Z(str(tmp_path / 'new' / 'tables'))
    assert (tmp_path / 'new/tables/gsf_Z008A017.dat').is_file()


@pytest.mark.parametrize('parameters, second', [
    # Headers of the 238U and 16O files in RIPL-4 gamma/smlo_E1.zip.
    ('Er1 = 11.240,  Wr1 =  3.540,  S1 =   0.533,  Er2 = 14.450,  Wr2 =  4.260,  S2 =   0.604,  beta=  0.236',
     (14.45, 4.26, 0.604)),
    ('Er1 = 23.780,  Wr1 =  5.670,  S1 =   1.028,  beta=  0.023', (None, None, None)),
])
def test_smlo_e1_keeps_both_resonance_peaks(tmp_path, parameters, second):
    source = tmp_path / 'fe1_the_092_238_photoabs_h_SMLO.dat'
    source.write_text(f'# Z = 92, A =238\n# Parameters:  {parameters}\n'
                      '#   E         T=0.0\n    0.100   0.273E-10\n')
    db = gamma.smlo_e1.Database()
    db.load(str(source))
    entry = db.data[Nuclide(Z=92, A=238)]
    assert (entry['Er2'], entry['Wr2'], entry['S2']) == second
    assert entry['beta'] == float(parameters.split()[-1])


@pytest.mark.parametrize('load', [gamma.exp.load_slo, gamma.exp.load_mlo])
def test_compact_ripl3_gdr_retains_repeated_fits_and_uncertainties(tmp_path, load):
    source = tmp_path / 'compact.dat'
    source.write_text(
        '# Z A El Reac E1 CS1 W1 E2 CS2 W2 E_{min}-E_{max} Ref\n'
        '   6  12 C   0 22.79 15.7 3.62 13.0 - 25.0 63Bur\n'
        '                0.07 0.7 0.28\n'
        '   6  12 C   2 22.64 19.9 3.39 26.50 20.5 4.56 20.1 - 28.0 03Var\n'
        '                0.10 0.8 0.34 0.20 1.0 0.40\n'
    )
    db = load(file_path=str(source))
    first, second = db.get_fits(Nuclide(Z=6, A=12))
    assert (first.reac, first.CSp1, first.Wr1, first.dCSp1) == (0, 15.7, 3.62, .7)
    assert (second.reac, second.CSp2, second.dWr2, second.reference) == (2, 20.5, .4, '03Var')
    assert first.Er2 is None
    output = tmp_path / 'saved.dat'
    db.save(str(output))
    assert load(file_path=str(output)).fits == db.fits


class TestGDRTheoretical:
    """Tests for the theoretical Giant Dipole Resonance parameters.

    The legacy ``gdr-parameters-theor.dat`` file is not shipped in the
    public github RIPL-4 release; tests are skipped when absent.
    """

    def test_load_from_directory(self, ripl_path):
        db = gamma.gdr.load(directory=ripl_path)
        assert db is not None
        if len(db.data) == 0:
            pytest.skip(
                "gdr-parameters-theor.dat not present in github RIPL-4 layout"
            )
        assert len(db.data) > 0

    def test_get_gdr_parameters(self, ripl_path):
        db = gamma.gdr.load(directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("gdr-parameters-theor.dat not present")
        n = Nuclide(Z=14, A=28)
        if n in db.data:
            entry = db.get(n)
            assert entry is not None
            assert entry.E1 is not None
            assert entry.W1 is not None

    def test_gdr_values_reasonable(self, ripl_path):
        db = gamma.gdr.load(directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("gdr-parameters-theor.dat not present")
        for n, entry in list(db.data.items())[:50]:
            if entry.E1 is not None:
                assert 5 < entry.E1 < 35, f"E1 out of range for {n}"
            if entry.E2 is not None:
                assert 5 < entry.E2 < 35, f"E2 out of range for {n}"
            if entry.W1 is not None:
                assert 0 < entry.W1 < 20, f"W1 out of range for {n}"

    def test_write_and_read_roundtrip(self, ripl_path, temp_output_dir):
        db = gamma.gdr.load(directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("gdr-parameters-theor.dat not present")
        output_path = os.path.join(temp_output_dir, "test_gdr.dat")
        db.save(output_path)
        # gdr.load() does not accept file_path; build a fresh DB and reload
        db2 = gamma.gdr.Database()
        db2.load(output_path)
        for n in list(db.data.keys())[:10]:
            orig = db.get(n)
            new = db2.get(n)
            if orig.E1 is not None and new.E1 is not None:
                assert orig.E1 == pytest.approx(new.E1, rel=1e-3)


class TestGammaStrengthFunction:
    """Tests for the gamma-ray strength function database.

    The legacy ``gamma/gamma-strength-micro`` directory is replaced in the
    github release by per-Z D1M+QRPA tables under ``gamma/d1m/``. The GSF
    loader automatically falls back to those tables when the legacy directory
    is absent, preserving the ``data[n]['U']`` / ``data[n]['fE1']`` schema.
    """

    def test_load_all(self, ripl_path):
        db = gamma.gsf.load_all(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_gsf_energy_grid(self, ripl_path):
        db = gamma.gsf.load_all(directory=ripl_path)
        for n in list(db.data.keys())[:5]:
            data = db.data[n]
            assert 'U' in data
            assert 'fE1' in data
            assert len(data['U']) > 100
            assert min(data['U']) < 1.0
            # D1M tables go up to 30 MeV; older legacy went past 20 MeV
            assert max(data['U']) > 20.0

    def test_gsf_values_positive(self, ripl_path):
        db = gamma.gsf.load_all(directory=ripl_path)
        for n in list(db.data.keys())[:10]:
            data = db.data[n]
            for fE1 in data['fE1']:
                if fE1 is not None:
                    assert fE1 >= 0, f"Negative GSF value for {n}"

    def test_d1m_fallback_uses_e1_and_supports_zipped_layout(self, ripl_path):
        """GSF fallback uses E1 values, including for single-nucleus loads."""
        n = Nuclide(Z=82, A=208)
        all_data = gamma.gsf.load_all(directory=ripl_path)
        one_data = gamma.gsf.load_nucleus(n, directory=ripl_path)
        expected = 3.201e-6
        assert all_data.data[n]['fE1'][all_data.data[n]['U'].index(13.5)] == pytest.approx(
            expected, rel=1e-4)
        assert one_data.data[n]['fE1'][one_data.data[n]['U'].index(13.5)] == pytest.approx(
            expected, rel=1e-4)


class TestExperimentalGDR:
    """Tests for the RIPL-4 SLO / SMLO experimental GDR fits."""

    def test_load_slo_from_directory(self, ripl_path):
        db = gamma.exp.load_slo(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_load_smlo_from_directory(self, ripl_path):
        db = gamma.exp.load_smlo(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_load_mlo_alias(self, ripl_path):
        """Loading 'MLO' should redirect to SMLO data."""
        smlo = gamma.exp.load_smlo(directory=ripl_path)
        mlo  = gamma.exp.load_mlo(directory=ripl_path)
        assert len(mlo.data) == len(smlo.data)

    def test_load_slo_errors(self, ripl_path):
        """Two-line errors file should populate dEr1/dWr1 etc."""
        db = gamma.exp.load_slo(directory=ripl_path, errors=True)
        assert db is not None
        # Should contain uncertainty values
        for entry in list(db.data.values())[:5]:
            if entry.Er1 is not None:
                assert hasattr(entry, 'dEr1')

    def test_natural_rows_do_not_overwrite_isotopes(self, ripl_path):
        """Natural-composition rows (A = 0) are kept apart from isotopes.

        They used to be stored under A = 2Z, which replaced the C-12, O-16,
        Mg-24, Si-28, S-32 and Ca-40 rows. File rows (SMLO, recommended):
            6  12 C      22.90    3.69
            6   0 C      23.14    4.24
        """
        db = gamma.exp.load_smlo(directory=ripl_path)

        c12 = db.data[Nuclide(Z=6, A=12)]
        assert (c12.Er1, c12.Wr1, c12.Id) == (pytest.approx(22.90), pytest.approx(3.69), None)

        nat_c = db.data[Nuclide(Z=6, A=0)]
        assert (nat_c.Er1, nat_c.Wr1, nat_c.Id) == (pytest.approx(23.14), pytest.approx(4.24), 'nat')

        # Every row of the recommended file is loaded: 144 isotopes and
        # 19 natural elements (readme), and no made-up A = 2Z nuclides.
        assert len(db.data) == 163
        assert sum(1 for n in db.data if n.A == 0) == 19
        assert Nuclide(Z=82, A=164) not in db.data

    def test_natural_rows_round_trip(self, ripl_path, tmp_path):
        """Writing the database back keeps A = 0 for natural rows."""
        db = gamma.exp.load_smlo(directory=ripl_path)
        out = tmp_path / 'smlo.dat'
        gamma.exp.write_smlo_ascii_file(str(out), db.data)
        again = gamma.exp.SMLO_Database()
        again.load(str(out))
        assert set(again.data) == set(db.data)

    @pytest.mark.parametrize('loader', ['load_slo', 'load_smlo'])
    def test_errors_file_keeps_every_fit(self, ripl_path, loader):
        """The errors files hold several fits per nuclide; all are kept.

        The readme gives 478 entries (one per nuclide and type of
        experimental data, the Id column). Previously only the last fit per
        nuclide was kept.
        """
        db = getattr(gamma.exp, loader)(directory=ripl_path, errors=True)
        assert len(db.data) == 163
        assert sum(len(f) for f in db.fits.values()) == 478

        # Li-6 rows in file order: Id 2, then Id 4.
        li6 = Nuclide(Z=3, A=6)
        assert [f.Id for f in db.get_fits(li6)] == ['2', '4']
        assert db.data[li6] is db.get_fits(li6)[0]

    @pytest.mark.parametrize('loader', ['load_slo', 'load_smlo'])
    def test_errors_file_first_fit_is_recommended(self, ripl_path, loader):
        """data[n] is the first fit, which the readme calls recommended.

        It must match the recommended file for every nuclide.
        """
        load = getattr(gamma.exp, loader)
        rec = load(directory=ripl_path)
        err = load(directory=ripl_path, errors=True)
        assert set(err.data) == set(rec.data)
        fields = ('Er1', 'Wr1', 'Sr1', 'CSp1', 'Er2', 'Wr2', 'Sr2', 'CSp2', 'Sr')
        for n, r in rec.data.items():
            e = err.data[n]
            for f in fields:
                assert getattr(e, f) == pytest.approx(getattr(r, f)), (n, f)

    def test_filter_keeps_fits(self, ripl_path):
        """A filtered errors database still has every fit of its nuclides."""
        db = gamma.exp.load_smlo(directory=ripl_path, errors=True)
        li = db.filter(Z=3)
        assert set(li.fits) == set(li.data)
        assert [f.Id for f in li.get_fits(Nuclide(Z=3, A=6))] == ['2', '4']

    @pytest.mark.parametrize('loader', ['load_slo', 'load_smlo'])
    def test_errors_table_round_trip(self, ripl_path, tmp_path, loader):
        """Saving an errors table writes the two-line layout with every fit.

        It used to write the one-line recommended layout, which kept only
        the recommended fit of each nuclide and dropped the uncertainties.
        """
        db = getattr(gamma.exp, loader)(directory=ripl_path, errors=True)
        out = tmp_path / 'errors.dat'
        db.save(str(out))

        again = getattr(gamma.exp, loader)(file_path=str(out))
        assert again.errors_layout
        assert set(again.fits) == set(db.fits)
        fields = ('Id', 'Er1', 'Wr1', 'Sr1', 'CSp1', 'Er2', 'Wr2', 'Sr2', 'CSp2', 'Sr',
                  'dEr1', 'dWr1', 'dSr1', 'dCSp1', 'dEr2', 'dWr2', 'dSr2', 'dCSp2', 'dSr',
                  'Emin', 'Emax', 'reference')
        for n, fits in db.fits.items():
            assert len(again.fits[n]) == len(fits), n
            for a, b in zip(fits, again.fits[n]):
                for f in fields:
                    # nan_ok: the SLO file has a literal NaN (V-51, Id 4b, dCSp2).
                    assert getattr(b, f) == pytest.approx(getattr(a, f), nan_ok=True), (n, a.Id, f)

    def test_filtered_errors_table_saves_errors_layout(self, ripl_path, tmp_path):
        db = gamma.exp.load_smlo(directory=ripl_path, errors=True).filter(Z=82)
        out = tmp_path / 'pb.dat'
        db.save(str(out))
        again = gamma.exp.load_smlo(file_path=str(out))
        assert len(again.get_fits(Nuclide(Z=82, A=208))) == 9

    def test_get_fits_missing_nuclide_raises(self, ripl_path):
        from riplpy.exceptions import NucleusNotFoundError
        db = gamma.exp.load_smlo(directory=ripl_path, errors=True)
        with pytest.raises(NucleusNotFoundError):
            db.get_fits(Nuclide(Z=26, A=56))

    def test_recommended_file_has_one_fit_each(self, ripl_path):
        """The single-line recommended file gives one fit per nuclide."""
        db = gamma.exp.load_smlo(directory=ripl_path)
        assert all(len(f) == 1 for f in db.fits.values())
        assert len(db.fits) == len(db.data)

    def test_experimental_vs_systematics_overlap(self, ripl_path):
        exp_db = gamma.exp.load_slo(directory=ripl_path)
        sys_db = gamma.systematics.load_slo(directory=ripl_path)
        common = set(exp_db.data.keys()) & set(sys_db.data.keys())
        assert len(common) > 0


class TestSystematicsGDR:
    """Tests for the SLO/SMLO experimental+systematics compilation."""

    def test_load_slo(self, ripl_path):
        db = gamma.systematics.load_slo(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 1000  # ~8980 entries in the github release

    def test_load_smlo(self, ripl_path):
        db = gamma.systematics.load_smlo(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 1000

    def test_In_flag_values(self, ripl_path):
        db = gamma.systematics.load_slo(directory=ripl_path)
        seen = set()
        for entry in list(db.data.values())[:200]:
            if entry.In is not None:
                seen.add(entry.In)
        # Should see both 0 (systematics) and 1 (experimental)
        assert seen <= {0, 1}


class TestD1M:
    """Tests for the D1M+QRPA microscopic PSF tables."""

    def test_load_all(self, ripl_path):
        db = gamma.d1m.load_all(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0
        assert all(entry.T[0].startswith('U=') for entry in db.data.values())

    def test_load_all_keeps_e1_and_m1_separate(self, ripl_path):
        """The bulk reader selects E1 files and exposes M1 through its own API."""
        e1 = gamma.d1m.load_all(directory=ripl_path)
        m1 = gamma.d1m.load_all_multipolarity('m1', directory=ripl_path)
        pb208 = Nuclide(Z=82, A=208)
        assert pb208 in e1.data
        assert pb208 in m1.data
        assert e1.data[pb208].T[0] == 'U=000MeV'
        assert m1.data[pb208].T[0] == 'T=0'
        assert 'fM1' in m1.data[pb208] and 'fE1' not in m1.data[pb208]
        assert e1.data[pb208].fE1[e1.data[pb208].U.index(13.5)] == pytest.approx(
            3.201e-6, rel=1e-4)
        assert m1.data[pb208].fM1[m1.data[pb208].U.index(13.5)] == pytest.approx(
            4.410e-10, rel=1e-4)

    def test_load_all_rejects_unknown_multipolarity(self, ripl_path):
        with pytest.raises(ValueError, match="multipolarity must be 'e1' or 'm1'"):
            gamma.d1m.load_all_multipolarity('e2', directory=ripl_path)

    def test_entry_shape(self, ripl_path):
        db = gamma.d1m.load_all(directory=ripl_path)
        # Check the first few entries
        for n in list(db.data.keys())[:3]:
            pkt = db.data[n]
            assert 'U' in pkt and 'fE1' in pkt
            assert len(pkt['U']) > 100
            # 10 temperature columns expected
            assert isinstance(pkt['fE1_T'][0], list)

    def test_load_element(self, ripl_path):
        db = gamma.d1m.load_element(Z=8, directory=ripl_path)
        assert len(db.data) > 0
        for n in db.data:
            assert n.Z == 8

    def test_load_element_rejects_unknown_multipolarity(self, ripl_path):
        with pytest.raises(ValueError, match="multipolarity must be 'e1' or 'm1'"):
            gamma.d1m.load_element(Z=82, directory=ripl_path, multipolarity='e2')


class TestSMLO_E1:
    """Tests for the per-nucleus SMLO E1 photoabsorption tables."""

    def test_load_single_nucleus(self, ripl_path):
        # Just load one nucleus rather than the whole 8980-file directory
        db = gamma.smlo_e1.load_nucleus(Nuclide(Z=8, A=16), directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("smlo_E1 not available in this RIPL layout")
        assert Nuclide(Z=8, A=16) in db.data
        pkt = db.data[Nuclide(Z=8, A=16)]
        assert 'U' in pkt and 'fE1' in pkt
        assert len(pkt['U']) > 100


class TestSMLO_M1:
    """Tests for the per-Z SMLO M1 strength tables."""

    def test_load_element(self, ripl_path):
        db = gamma.smlo_m1.load_element(Z=26, directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("smlo_M1 not available")
        for n in db.data:
            assert n.Z == 26
            packet = db.data[n]
            assert packet['fM1'] is packet['fE1']
            assert packet['fM1_T'] is packet['fE1_T']


def test_theory_gdr_marshaller_sequences_and_roundtrip():
    from riplpy.gamma.core import Theory_GDR_Parameter, Theory_GDR_ParameterMarshaller
    n = Nuclide(Z=26, A=56)
    original = Theory_GDR_Parameter(n=n, eta=0.5, E1=15.0, W1=4.0, E2=0.0, W2=0.0)
    values = Theory_GDR_ParameterMarshaller.to_tuple(original)
    assert values == tuple(Theory_GDR_ParameterMarshaller.to_list(original))
    restored = Theory_GDR_ParameterMarshaller.from_ascii_string(
        Theory_GDR_ParameterMarshaller.to_ascii_string(original))
    assert restored.eta == pytest.approx(original.eta)


class TestTLO:
    """Tests for the per-Z TLO E1 strength tables."""

    def test_load_element(self, ripl_path):
        db = gamma.tlo.load_element(Z=34, directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("TLO data not available")
        for n in db.data:
            assert n.Z == 34
            pkt = db.data[n]
            assert 'U' in pkt and 'fE1' in pkt
            assert 'beta' in pkt


class TestPSFDatabase:
    """Smoke tests for the partial PSF experimental database loader."""

    def test_load_category_arcdrc(self, ripl_path):
        db = gamma.psf.load_category('arcdrc', directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("PSF arcdrc data not available")
        assert len(db.data) > 0
        # Entries may be a list of packages (multiple datasets per nucleus)
        for n, entries in list(db.data.items())[:3]:
            assert n.Z > 0 and n.A > 0


class TestGammaSectionLoad:
    """Verify ``gamma.load(directory)`` populates the expected attributes."""

    def test_section_load_does_not_raise(self, ripl_path):
        gamma.load(directory=ripl_path)
        # Attributes that should always be present
        for attr in (
            'gsf', 'theory_gdr', 'experiment_slo', 'experiment_smlo',
            'experiment_mlo', 'experiment_systematics_slo',
            'experiment_systematics_smlo', 'gsf_d1m', 'smlo_m1', 'tlo', 'psf',
        ):
            assert hasattr(gamma.db, attr), f"db.{attr} missing"


def _databases_with_fits():
    from riplpy.gamma import exp, legacy_exp
    from riplpy.resonances import pwave
    tin = Nuclide(Z=50, A=120)
    return [
        (exp.SLO_Database, tin, [exp.Entry(n=tin, Er1=value) for value in (15.3, 15.4, 99.0)]),
        (legacy_exp.Database, tin,
         [legacy_exp.Entry(n=tin, E1=value) for value in (15.3, 15.4, 99.0)]),
        (pwave.Database, tin, [pwave.Entry(n=tin, L=1, Str=value) for value in (1.0, 2.0, 99.0)]),
    ]


@pytest.mark.parametrize('case', range(3))
def test_edits_reach_the_stored_fits(case):
    """Exports and save() use the fits, so an edited table used to keep the old values."""
    database, nucleus, (first, second, new) = _databases_with_fits()[case]
    db = database({nucleus: [first, second]}) if case else database()
    if not case:
        db.data[nucleus], db.fits[nucleus] = first, [first, second]
    old = db.data[nucleus]
    db.set(nucleus, new)
    assert db.get(nucleus) is new
    kept = second if old is first else first
    assert sorted(map(id, db.get_fits(nucleus))) == sorted(map(id, (new, kept)))
    other = Nuclide(Z=50, A=122)
    db.insert(other, new)
    assert db.get_fits(other) == [new]
    db.remove(nucleus)
    assert nucleus not in db.fits
    db.clear()
    assert not db.fits and not db.to_list()


def test_loading_the_gdr_fits_again_replaces_them(ripl_path, tmp_path):
    from riplpy.gamma import exp
    db = exp.load_slo(directory=ripl_path, errors=True)
    saved = tmp_path / 'saved.dat'
    db.save(saved)
    db.load(saved)
    assert db.fits == exp.load_slo(directory=ripl_path, errors=True).fits


def test_photon_strength_is_not_taken_from_a_wide_energy_bin(tmp_path):
    """Two photonuclear files start with a bin wider than 1 MeV, which was returned as strength."""
    path = tmp_path / 'fe1_exp_002_004_photoabs_1957Gor.dat'
    path.write_text('# Z =  2, A =  4\n# Col 1: photon energy E in MeV\n# Col 2: bin width dE in MeV\n'
                    '# Col 3: dipole strength f1 in MeV^-3\n# Col 4: uncertainty df1 in MeV^-3\n'
                    '    21.200     2.400    1.230E-08    2.000E-09\n')
    entry = gamma.psf.read_ascii_file(str(path))[Nuclide(Z=2, A=4)]
    assert entry['f'] == [1.23e-8]


@pytest.mark.parametrize('label, field', [
    ('lower limit for f1 in MeV^-3 from uncertainty analysis', 'f_lower'),
    ('upper limit for f1 in MeV^-3 from uncertainty analysis', 'f_upper'),
    ('dipole strength f1 to diagonal 2 arbitrary units', 'f_relative'),
    ('dipole strength f1 in MeV^-3', 'f')])
def test_psf_limits_and_relative_strengths_are_not_strengths(tmp_path, label, field):
    """PSFDatabase v2024.1 has 6 files of limits and 30 in arbitrary units."""
    path = tmp_path / 'f1_exp_039_089_NRF.dat'
    path.write_text(f"""# Z = 39, A = 89
# Col  1: photon energy E in MeV
# Col  2: bin width dE in MeV
# Col  3: {label}
# Col  4: systematic lower uncertainty df1 in MeV^-3
     5.000     0.100   0.212E-07   0.872E-08
     5.100     0.100   0.204E-07   0.135E-07
""")
    db = gamma.psf.load(file_path=str(path))
    entry, = db.data[Nuclide(Z=39, A=89)]
    values = {name: entry[name] for name in ('f', 'f_lower', 'f_upper', 'f_relative')}
    assert values.pop(field) == [2.12e-8, 2.04e-8]
    assert set(values.values()) == {None}
    row = next(iter(db.iter_records()))
    assert row[field] == [2.12e-8, 2.04e-8]


@pytest.mark.parametrize('name', ['gdr_parameters&errors_exp_slo.dat', 'gdr_parameters&errors_exp_smlo.dat'])
def test_errors_table_saves_what_data_shows(ripl_path, tmp_path, name):
    """An entry deleted from data, or put there, directly is saved as data shows it."""
    from riplpy.gamma import exp
    cls = exp.SMLO_Database if 'smlo' in name else exp.SLO_Database
    db = cls()
    db.load(str(Path(ripl_path) / 'gamma' / name))
    gone, changed = list(db.data)[10], list(db.data)[20]
    del db.data[gone]
    db.data[changed] = exp.Entry(**{**vars(db.data[changed]), 'Er1': 99.5})
    db.save(str(tmp_path / name))
    back = cls()
    back.load(str(tmp_path / name))
    assert gone not in back.data
    assert back.data[changed].Er1 == 99.5
    assert len(back.fits[changed]) == len(db.fits[changed])
