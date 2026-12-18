# -*- coding: utf-8 -*-
"""Tests for the RIPLpy levels module.

Tests the reading and writing of nuclear level data from RIPL-4.
"""

import os
import pytest
from pathlib import Path

import riplpy.levels as levels
from riplpy.collections import Nuclide
from tests.checksums import accept


def test_level_fit_writer_preserves_chi_precision(tmp_path):
    source = tmp_path / 'levels-param.data'
    source.write_text(
        '   4   9 Be   8.22532   5.87877  -8.53831  15.70097  33  31   7   5'
        ' 22.40000  3.04900  1.115E-02 *     0             2.121\n'
    )
    db = levels.ct.load(file_path=str(source))
    assert db.get(Nuclide(Z=4, A=9)).Chi == .01115
    output = tmp_path / 'saved.dat'
    db.save(str(output))
    assert levels.ct.load(file_path=str(output)).data == db.data


def test_level_fit_that_was_not_made_is_none_and_saved_as_printed(tmp_path):
    """The table prints zeros for a temperature or a spin cutoff that was not determined."""
    rows = ('   1   2 H    0.00000   0.00000   0.00000   0.00000   1   1   1   1'
            '  0.00000  0.00000                  0             0.000\n'
            '   2  10 He   7.01710   4.26273   0.00000   1.00000   3   1   1   1'
            '  0.00000  0.00000                  0             0.000\n')
    source, saved = tmp_path / 'levels-param.data', tmp_path / 'saved.dat'
    source.write_text(rows)
    db = levels.ct.load(file_path=str(source))
    unfitted, systematic = db.data.values()
    assert (unfitted.T, unfitted.dT, unfitted.U0, unfitted.dU0, unfitted.sigma) == (None,) * 5
    # The first level lies at 0 MeV, so this zero is a value.
    assert unfitted.Umax == 0.0
    assert (systematic.T, systematic.U0, systematic.sigma) == (7.0171, 0.0, None)

    db.save(str(saved))
    assert [line.rstrip() for line in saved.read_text().splitlines() if line[0] != '#'] == [
        line.rstrip() for line in rows.splitlines()]


def test_level_scheme_uses_source_numbers_and_preserves_ascii_fields(tmp_path, monkeypatch):
    from riplpy.db import _DbAccessor

    source = tmp_path / 'levels' / 'z026.dat'
    source.parent.mkdir()
    # Three source levels. Level 3 has two transitions and two band assignments.
    level_rows = [
        '  1   0.000000   0.0  1 -1.000E+00  0 u                      0+  0',
        '  2   0.846778   2.0  1  6.070E-12  1 u                      2+  0',
        '  3   2.085105   4.0  0  6.400E-13  2 u                          0',
    ]
    source.write_text(
        ' 56Fe   56   26    3    3    3    2   11.197060   10.183592\n'
        + level_rows[0] + '\n' + level_rows[1] + '\n'
        + '                                          1     0.8468  9.997E-01  1.000E+00  2.960E-04\n'
        + level_rows[2].ljust(286) + '  0.031100  2 3\n'
        + '                                          1     2.0851  4.000E-01  4.000E-01  0.000E+00\n'
        + '                                          2     1.2383  6.000E-01  6.000E-01  0.000E+00\n'
    )
    accept(tmp_path)
    iron = Nuclide(Z=26, A=56)
    monkeypatch.setattr(levels, 'db', _DbAccessor())
    levels.load(directory=str(tmp_path))
    assert len(levels.db.constant_temperature) == 0
    db = levels.db.discrete_levels
    scheme = db.get(iron)
    transition = scheme.gammas[2][0]
    assert transition.to_level_number == 1
    assert scheme.levels[transition.to_level_index].energy == 0.0
    assert scheme.total_number_gammas == 3
    assert scheme.levels[2].parity_label == '?'
    assert (scheme.levels[2].shift, scheme.levels[2].band,
            scheme.levels[2].additional_bands) == (0.0311, 2, (3,))

    db.save(str(source))
    saved = source.read_text().splitlines()
    assert int(saved[0][20:25]) == 3
    assert saved[4][286:301] == '  0.031100  2 3'
    assert levels.discrete.load_element(26, directory=str(tmp_path)).get(iron) == scheme


def test_a_nuclide_cut_off_at_the_end_of_the_file_is_left_out(tmp_path):
    source = tmp_path / 'z026.dat'
    level = '{:3d}   {:f}   0.0  1 -1.000E+00  0 u                      0+  0\n'.format
    header = ' {0}Fe   {0}   26    2    0    2    2   11.197060   10.183592\n'.format
    source.write_text(header(56) + level(1, 0.) + level(2, .8) + header(57) + level(1, 0.))
    with pytest.warns(UserWarning, match='57Fe .*z026.dat'):
        data = levels.discrete.read_ascii_file(str(source))
    assert list(data) == [' 56Fe']


class TestLevelsCT:
    """Tests for the Constant Temperature fit parameters database."""

    def test_load_from_directory(self, ripl_path):
        """Test loading levels CT parameters from RIPL directory."""
        db = levels.ct.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_get_ct_parameters(self, ripl_path):
        """Test retrieving CT fit parameters for a nucleus."""
        db = levels.ct.load(directory=ripl_path)
        # Fe-56 should be in the database
        n = Nuclide(Z=26, A=56)
        if n in db.data:
            entry = db.get(n)
            assert entry is not None
            # Should have temperature T and back-shift U0
            assert hasattr(entry, 'T')
            assert hasattr(entry, 'U0')

    def test_has_discrete_level_info(self, ripl_path):
        """Test that entries have discrete level information."""
        db = levels.ct.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:50]:
            # Should have number of levels
            assert hasattr(entry, 'Nlev')
            assert hasattr(entry, 'Nmax')

    def test_temperature_values_reasonable(self, ripl_path):
        """Test that temperature values are in reasonable range."""
        db = levels.ct.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:100]:
            # Temperature typically 0-10 MeV (None for nuclei with no fit)
            if entry.T is not None:
                assert 0 < entry.T < 20, f"T out of range for {n}"

    def test_write_and_read_roundtrip(self, ripl_path, temp_output_dir):
        """Test that writing and re-reading produces identical data."""
        db = levels.ct.load(directory=ripl_path)

        # Write to temp file
        output_path = os.path.join(temp_output_dir, "test_levels_ct.dat")
        db.save(output_path)

        # Read back
        db2 = levels.ct.load(file_path=output_path)

        # Compare number of entries
        assert len(db.data) == len(db2.data)


class TestDiscreteLevels:
    """Tests for the discrete nuclear levels database."""

    def test_load_element(self, ripl_path):
        """Test loading discrete levels for a single element."""
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_write_read_preserves_half_life_precision(self, ripl_path, tmp_path):
        """The writer must retain the four significant digits in RIPL E10.3."""
        db = levels.discrete.load_element(Z=1, directory=ripl_path)
        path = tmp_path / 'hydrogen-levels.dat'
        db.save(str(path))

        again = levels.discrete.Database()
        again.load(str(path))

        n = Nuclide(Z=1, A=3)
        assert again.get(n).levels[0].halflife == pytest.approx(3.888e8)
        original_mode = db.get(n).levels[0].decay_modes[0]
        loaded_mode = again.get(n).levels[0].decay_modes[0]
        assert (loaded_mode.mode, loaded_mode.flag, loaded_mode.percent) == (
            original_mode.mode, original_mode.flag, original_mode.percent)

    def test_fe56_levels(self, ripl_path):
        """Test discrete levels for Fe-56 (well-studied nucleus)."""
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        n = Nuclide(Z=26, A=56)
        if n in db.data:
            entry = db.get(n)
            assert entry is not None
            # Fe-56 should have many known levels
            assert entry.num_levels > 0
            # Check ground state energy
            level_energies = entry.level_energies
            assert level_energies[0] == 0.0 or level_energies[0] < 0.01

    def test_blank_half_life_is_missing(self, ripl_path):
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        fe48 = db.get(Nuclide(Z=26, A=48))
        assert fe48.levels[1].halflife is None

    def test_decay_mode_probability_round_trips_at_file_precision(self, ripl_path, tmp_path):
        db = levels.discrete.load_element(Z=2, directory=ripl_path)
        path = tmp_path / 'helium-levels.dat'
        db.save(str(path))
        again = levels.discrete.Database()
        again.load(str(path))

        n = Nuclide(Z=2, A=6)
        original = [mode.percent for level in db.get(n).levels
                    for mode in level.decay_modes]
        loaded = [mode.percent for level in again.get(n).levels
                  for mode in level.decay_modes]
        assert original == loaded
        assert 0.000278 in loaded

    def test_tiny_decay_mode_probability_round_trips(self, ripl_path, tmp_path):
        db = levels.discrete.load_element(Z=4, directory=ripl_path)
        path = tmp_path / 'beryllium-levels.dat'
        db.save(str(path))
        again = levels.discrete.Database()
        again.load(str(path))

        n = Nuclide(Z=4, A=9)
        original = [mode.percent for level in db.get(n).levels
                    for mode in level.decay_modes]
        loaded = [mode.percent for level in again.get(n).levels
                  for mode in level.decay_modes]
        assert original == loaded
        assert 6.8e-08 in loaded

    def test_gamma_transition_probability_round_trips(self, ripl_path, tmp_path):
        db = levels.discrete.load_element(Z=3, directory=ripl_path)
        path = tmp_path / 'lithium-levels.dat'
        db.save(str(path))
        again = levels.discrete.Database()
        again.load(str(path))

        n = Nuclide(Z=3, A=6)
        original_gammas = db.get(n).gammas[3]
        loaded_gammas = again.get(n).gammas[3]
        assert [gamma.energy for gamma in original_gammas] == [
            gamma.energy for gamma in loaded_gammas]
        assert 3.5618 in [gamma.energy for gamma in loaded_gammas]
        assert db.get(n).gammas[2][0].prob_g == pytest.approx(0.9996)
        assert again.get(n).gammas[2][0].prob_g == db.get(n).gammas[2][0].prob_g

    def test_levels_have_spin_parity(self, ripl_path):
        """Test that levels have spin and parity information."""
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        for n, entry in list(db.data.items())[:5]:
            for level in entry.levels[:3]:
                # Should have spin and parity attributes
                assert hasattr(level, 'spin')
                assert hasattr(level, 'parity')

    def test_gamma_transitions(self, ripl_path):
        """Test that levels have associated gamma transitions."""
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        # Look for a nucleus with gamma transitions
        for n, entry in db.data.items():
            if entry.total_number_gammas > 0:
                # Should have gamma transition data
                assert len(entry.gammas) > 0
                break

    def test_level_energies_increasing(self, ripl_path):
        """Test that level energies are in increasing order."""
        db = levels.discrete.load_element(Z=26, directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            energies = entry.level_energies
            # Energies should be roughly increasing (within tolerance for isomers)
            for i in range(1, len(energies)):
                assert energies[i] >= energies[i-1] - 0.01, f"Non-increasing energy at level {i} for {n}"


class TestLevelsCoverage:
    """Tests for level data coverage."""

    def test_covers_many_elements(self, ripl_path):
        """Test that level database covers many elements."""
        db = levels.ct.load(directory=ripl_path)

        # Get unique Z values
        z_values = set(n.Z for n in db.data.keys())

        # Should cover many elements
        assert len(z_values) > 50


@pytest.mark.parametrize('removed', ['last', 'first'])
def test_a_level_scheme_without_all_its_gammas_is_left_out(ripl_path, tmp_path, removed):
    """Fe-48 has nine transitions. Eight of them used to be returned without a word."""
    from riplpy.levels import discrete
    lines = (Path(ripl_path) / 'levels' / 'z026.dat').read_text().splitlines(keepends=True)
    start = next(i for i, line in enumerate(lines) if line.split()[0] == '48Fe')
    end = next(i for i, line in enumerate(lines) if line.split()[0] == '49Fe')
    scheme, following = lines[start:end], lines[end:end + 3000]
    following = following[:next(i for i, line in enumerate(following) if line.split()[0] == '50Fe')]
    gammas = [i for i, line in enumerate(scheme) if line[:39].isspace()]
    path = tmp_path / 'levels.dat'
    path.write_text(''.join(scheme + following))
    db = discrete.Database()
    db.load(str(path))
    assert db.get(Nuclide(Z=26, A=48)).total_number_gammas == 9

    del scheme[gammas[-1 if removed == 'last' else 0]]
    path.write_text(''.join(scheme + following))
    db = discrete.Database()
    with pytest.warns(UserWarning, match='48Fe'):
        db.load(str(path))
    assert [n.A for n in db.data] == [49]


def test_saved_scheme_counts_the_gammas_that_are_written(ripl_path, tmp_path):
    from riplpy.levels import discrete
    db = discrete.load_element(26, ripl_path).filter(A=56)
    entry = db.get(Nuclide(Z=26, A=56))
    entry.levels = entry.levels[:5]
    db.save(str(tmp_path / 'saved.dat'))
    again = discrete.Database()
    again.load(str(tmp_path / 'saved.dat'))
    assert again.get(Nuclide(Z=26, A=56)).num_levels == 5
