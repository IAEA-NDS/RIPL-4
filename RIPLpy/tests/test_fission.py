# -*- coding: utf-8 -*-
"""Tests for the RIPLpy fission module.

Tests the reading and writing of fission barrier data from RIPL-4.
"""

import os
import pytest
from pathlib import Path

import riplpy.fission as fission
from riplpy.collections import Nuclide


class TestEmpiricalBarriers:
    """Tests for the empirical fission barrier database."""

    def test_compact_table_round_trips_with_paths(self, tmp_path):
        source = tmp_path / 'empirical-barriers.dat'
        source.write_text(
            '# RIPL-3 double-humped record\n'
            ' 90 230 Th S 6.10 0.90 MA 6.80 0.60 0.832\n',
            encoding='utf-8',
        )
        db = fission.empirical.load(file_path=source)
        saved = tmp_path / 'copy.dat'
        db.save(saved)
        assert fission.empirical.load(file_path=saved).data == db.data

    def test_load_from_directory(self, ripl_path):
        """Test loading empirical barriers from RIPL directory."""
        db = fission.empirical.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_get_barrier_heights(self, ripl_path):
        """Test retrieving barrier heights for actinide nucleus."""
        db = fission.empirical.load(directory=ripl_path)
        # U-238 is a well-studied fissioning nucleus
        n = Nuclide(Z=92, A=238)
        if n in db.data:
            entry = db.get(n)
            assert entry is not None
            # Should have first barrier height
            assert entry.Ea is not None or entry.Eb is not None

    def test_barrier_values_reasonable(self, ripl_path):
        """Test that barrier heights are in reasonable range."""
        db = fission.empirical.load(directory=ripl_path)
        for n, entry in db.data.items():
            # Fission barrier heights typically 0-30 MeV
            if entry.Ea is not None:
                assert 0 < entry.Ea < 40, f"Barrier Ea out of range for {n}"
            if entry.Eb is not None:
                assert 0 < entry.Eb < 40, f"Barrier Eb out of range for {n}"


def test_unloaded_legacy_hfb_paths_are_exposed_as_deferred(tmp_path, monkeypatch):
    from riplpy.db import _DbAccessor

    accessor = _DbAccessor()
    monkeypatch.setattr(fission, 'db', accessor)
    monkeypatch.setattr(fission, '_deferred', ())

    fission.load(directory=str(tmp_path), include_paths=False)

    assert accessor.hfbpath_hfb2007 is None
    assert 'hfbpath_hfb2007' in fission._deferred


class TestEmpireBarriers:
    def test_marked_third_barrier_round_trips(self, tmp_path):
        """The optional leading marker must not be mistaken for atomic number."""
        from riplpy.fission.empire import Entry, read_ascii_file, write_ascii_file

        n = Nuclide(Z=92, A=238)
        entry = Entry(n=n, symmetry='AS', Va=5.1, hwa=None, Symb='AS',
                      Vb=5.7, hwb=0.9, Vc=6.2, Deltaf=0.1)
        path = tmp_path / 'empire-marked.dat'

        write_ascii_file(str(path), {n: entry})
        loaded = read_ascii_file(str(path))

        assert set(loaded) == {n}
        assert loaded[n]['Va'] == pytest.approx(5.1)
        assert loaded[n]['hwa'] is None
        assert loaded[n]['Vb'] == pytest.approx(5.7)
        assert loaded[n]['Vc'] == pytest.approx(6.2)
        assert loaded[n]['Deltaf'] == pytest.approx(0.1)


class TestEmpiricalNew:
    """Tests for the new empirical fission barrier database."""

    def test_load_from_directory(self, ripl_path):
        """Test loading new empirical barriers from RIPL directory."""
        db = fission.empirical_new.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_has_uncertainties(self, ripl_path):
        """Test that new format includes uncertainties."""
        db = fission.empirical_new.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            # New format should have uncertainty estimates
            assert hasattr(entry, 'dVa') or hasattr(entry, 'dVb')


class TestHFBBarriers:
    """Tests for the legacy HFB fission barrier database.

    The legacy ``empirical-hfb-barriers.dat`` file is no longer shipped with
    the RIPL-4 GitHub release layout. The loader returns an empty database
    instead of raising. These tests are skipped when the file is absent.
    """

    def test_load_from_directory(self, ripl_path):
        """Test loading HFB barriers from RIPL directory (skipped if absent)."""
        db = fission.hfb.load(directory=ripl_path)
        assert db is not None
        if len(db.data) == 0:
            pytest.skip("Legacy HFB barrier file (empirical-hfb-barriers.dat) not present in RIPL-4 layout")
        assert len(db.data) > 0

    def test_has_inner_outer_barriers(self, ripl_path):
        """Test that HFB data has inner and outer barrier info (skipped if absent)."""
        db = fission.hfb.load(directory=ripl_path)
        if len(db.data) == 0:
            pytest.skip("Legacy HFB barrier file not present in RIPL-4 layout")
        for n, entry in list(db.data.items())[:10]:
            # HFB should have inner (Bin) and outer (Bout) barriers
            assert hasattr(entry, 'Bin')
            assert hasattr(entry, 'Bout')


class TestBSkG3Barriers:
    """Tests for the BSkG3 fission barrier database."""

    def test_load_from_directory(self, ripl_path):
        """Test loading BSkG3 barriers from RIPL directory."""
        db = fission.bskg3.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_has_deformation_parameters(self, ripl_path):
        """Test that BSkG3 data has deformation info."""
        db = fission.bskg3.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            # BSkG3 should have deformation info for barriers
            assert hasattr(entry, 'inner') or hasattr(entry, 'outer1')

    def test_absent_barriers_are_not_zero(self, ripl_path, tmp_path):
        """The file fills the columns of a barrier that does not exist with zeros."""
        absent = {'E[MeV]': None, 'B20': None, 'B22': None, 'B30': None}
        db = fission.bskg3.load(directory=ripl_path)
        counts = {name: sum(getattr(entry, name) == absent for entry in db.data.values())
                  for name in ('inner', 'outer1', 'outer2', 'isomer', 'isomer2')}
        assert counts == {'inner': 0, 'outer1': 847, 'outer2': 1863, 'isomer': 845, 'isomer2': 1863}
        # Eight isomers lie at 0 MeV with a deformation. They are real entries.
        assert sum(entry.isomer['E[MeV]'] == 0 for entry in db.data.values()) == 8

        db.save(str(tmp_path / 'saved.dat'))
        source = os.path.join(ripl_path, 'fission', 'barriers-bskg3.dat')
        saved, original = ([[float(x) for x in line.split()] for line in open(path, encoding='utf-8')
                            if line.strip() and not line.startswith('#')]
                           for path in (tmp_path / 'saved.dat', source))
        assert saved == original


class TestD1MBarriers:
    """Tests for the D1M HFB fission barrier database (RIPL-4)."""

    def test_load_from_directory(self, ripl_path):
        """Test loading D1M barriers from the RIPL directory."""
        db = fission.d1m.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_has_inner_outer_sections(self, ripl_path):
        """Test that each entry has inner and outer barrier sections."""
        db = fission.d1m.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:5]:
            assert entry.inner is not None
            assert entry.outer is not None
            assert 'E[MeV]' in entry.inner and 'B20' in entry.inner
            assert 'E[MeV]' in entry.outer and 'B20' in entry.outer

    def test_columns_match_file(self, ripl_path):
        """Test that all 11 columns (including B22) land in the right fields.

        File rows:
          90 140 230     6.624  0.75  0.00  0.45     6.629  0.77  0.00  0.47
          92 144 236     5.049  0.19  0.00  0.00     5.915  0.39  0.00  0.14
        """
        db = fission.d1m.load(directory=ripl_path)
        expected = {
            (90, 230): ({'E[MeV]': 6.624, 'B20': 0.75, 'B22': 0.00, 'B30': 0.45},
                        {'E[MeV]': 6.629, 'B20': 0.77, 'B22': 0.00, 'B30': 0.47}),
            (92, 236): ({'E[MeV]': 5.049, 'B20': 0.19, 'B22': 0.00, 'B30': 0.00},
                        {'E[MeV]': 5.915, 'B20': 0.39, 'B22': 0.00, 'B30': 0.14}),
        }
        for (Z, A), (inner, outer) in expected.items():
            entry = db.data[Nuclide(Z=Z, A=A)]
            assert entry.inner == pytest.approx(inner)
            assert entry.outer == pytest.approx(outer)


class TestFissionComparison:
    """Tests comparing different fission barrier models."""

    def test_empirical_and_hfb_have_common_nuclei(self, ripl_path):
        """Test that empirical and HFB share common nuclei."""
        emp = fission.empirical.load(directory=ripl_path)
        hfb = fission.hfb.load(directory=ripl_path)

        if len(hfb.data) == 0:
            pytest.skip("Legacy HFB barrier file not present in RIPL-4 layout")

        # Find common nuclei
        common = set(emp.data.keys()) & set(hfb.data.keys())
        # Fission data is limited to heavy nuclei, so may have fewer common entries
        assert len(common) >= 10


@pytest.mark.parametrize('model', list(fission.BARRIER_MODELS))
def test_missing_nuclide_raises_the_documented_error(ripl_path, model):
    import riplpy
    from riplpy.exceptions import NucleusNotFoundError
    fission.load(directory=ripl_path)
    with pytest.raises(NucleusNotFoundError):
        riplpy.get_fission_barrier(8, 16, model=model)


def test_repeated_fission_path_keeps_the_one_that_matches_the_barrier_table(tmp_path):
    """hfbpath-bskg3/z097.dat gives Bk-243 twice. barriers-bskg3.dat agrees with the first."""
    from riplpy import Nuclide
    from riplpy.fission import hfbpath
    title = '# Z=  97 A=  243 Bk   nbeta=   2 Egs=   -1825.782 MeV  \n'
    row = '      {:.3f}      0.000      0.000      {:.3f}      0.085      {:2d}\n'
    path = tmp_path / 'z097.dat'
    path.write_text(title + row.format(0.280, 0.000, -1) + row.format(0.591, 6.215, 1)
                    + title + row.format(0.280, 0.001, -1) + row.format(0.581, 5.808, 1))
    entry = hfbpath.read_ascii_file(str(path))[Nuclide(Z=97, A=243)]
    assert entry['dE'] == [0.0, 6.215]
    assert entry['beta20'] == [0.28, 0.591]
