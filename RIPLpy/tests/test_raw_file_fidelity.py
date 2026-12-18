# -*- coding: utf-8 -*-
"""Regression tests: what riplpy reads and writes must agree with the raw RIPL files.

A reader that cuts a column in the wrong place still round-trips: it reads the
wrong number, writes the wrong number, and reads the same wrong number back.
The only check that catches that is a comparison with the raw file made by code
that does not share the reader's format string. Each test here therefore parses
the raw file with its own small parser (fixed column slices or whitespace
tokens, no ``fortranformat``, no riplpy reader) and compares every row.

Three defects found in the 0.9 assessment on 2026-12-11 are covered:

* the HFB-27 mass writer dropped the ``beta20`` column,
* the EMPIRE empirical fission barrier reader cut the curvature columns one
  character short and parsed the format legend at the end of the file as a
  nucleus,
* the Myers-Swiatecki shell correction reader lost the minus sign of ``beta4``.

Further defects found on 2026-12-12 are covered at the end of the file.

The tests that need real data use the ``ripl_path`` fixture (RIPL-4 GitHub
layout) and skip when it is absent. Each also has a small synthetic version that
runs anywhere, using lines copied verbatim from the published files.
"""

import os
import re

import pytest

import riplpy.db as _db
import riplpy.masses as masses
import riplpy.densities as densities
from riplpy.collections import Nuclide
from riplpy import levels, optical, resonances
from riplpy.fission import empire
from riplpy.optical import coupled_channel


# ---------------------------------------------------------------------------
# HFB-27 mass table
# ---------------------------------------------------------------------------

# Fixed column slices of mass-hfb27.dat (format 2i4,1x,a2,1x,i1,3f10.3,2f8.3,f8.3).
_HFB27_SPANS = {
    'Z': (0, 4), 'A': (4, 8), 'flag': (12, 13),
    'Mexp': (13, 23), 'Err': (23, 33), 'Mth': (33, 43),
    'beta20': (43, 51), 'beta40': (51, 59), 'Rch': (59, 67),
}

# 238U and 208Pb, copied from the RIPL-4 file masses/mass-hfb27.dat.
_HFB27_SAMPLE = (
    '  82 208 Pb 2   -21.749     0.001   -21.566   0.000   0.000   5.502\n'
    '  92 238 U  2    47.308     0.001    47.391   0.280   0.130   5.838\n'
)


def _blank_or_float(text):
    text = text.strip()
    return float(text) if text else None


def _raw_hfb27(path):
    """Independent fixed-column parse of an HFB-27 file: {(Z, A): {field: value}}."""
    rows = {}
    with open(path, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            if line.startswith('#') or not line.strip():
                continue
            row = {name: line[a:b] for name, (a, b) in _HFB27_SPANS.items()}
            key = (int(row.pop('Z')), int(row.pop('A')))
            rows[key] = {name: _blank_or_float(text) for name, text in row.items()}
    return rows


class TestHFB27Writer:

    def test_save_keeps_quadrupole_deformation(self, tmp_path):
        """The written file must carry beta20, not shift beta40 and Rch left."""
        source = tmp_path / 'source.dat'
        source.write_text(_HFB27_SAMPLE)
        db = masses.hfb27.load(file_path=str(source))

        saved = tmp_path / 'saved.dat'
        db.save(str(saved))

        assert _raw_hfb27(saved) == _raw_hfb27(source)
        reloaded = masses.hfb27.load(file_path=str(saved)).get(Nuclide(Z=92, A=238))
        assert (reloaded.beta20, reloaded.beta40, reloaded.Rch) == (0.28, 0.13, 5.838)

    def test_save_keeps_blank_theory_columns_blank(self, tmp_path):
        """A blank value in the source stays blank in the written file."""
        source = tmp_path / 'source.dat'
        source.write_text('  82 208 Pb 2   -21.749     0.001                                 \n')
        db = masses.hfb27.load(file_path=str(source))
        saved = tmp_path / 'saved.dat'
        db.save(str(saved))
        assert _raw_hfb27(saved) == _raw_hfb27(source)

    def test_save_reproduces_every_row_of_the_source_file(self, ripl_path, tmp_path):
        source = os.path.join(ripl_path, 'masses', 'mass-hfb27.dat')
        saved = tmp_path / 'hfb27-saved.dat'
        masses.hfb27.load(directory=ripl_path).save(str(saved))

        raw, written = _raw_hfb27(source), _raw_hfb27(saved)

        assert set(written) == set(raw)
        different = [key for key in raw if raw[key] != written[key]]
        assert not different, (
            f'{len(different)} of {len(raw)} rows differ after save; first: '
            f'{different[0]} raw={raw[different[0]]} written={written[different[0]]}'
        )


# ---------------------------------------------------------------------------
# EMPIRE empirical fission barriers
# ---------------------------------------------------------------------------

# Rows copied from fission/empirical-barriers-new-EMPIRE.dat, tabs included.
# The Th-231 row has a tab between hwb and the last number; the Hg-198 row has
# only Va and trailing tabs; the two last lines are the file's format legend.
_EMPIRE_SAMPLE = (
    '# The tabulation is given for fissioning nuclei (those marked * are 3H)\n'
    '#                    All barrier heights, widths and uncertainties are in MeV \n'
    '#  Z   A  s   Syma    Va     hwa   Symb    Vb     hwb    Vc  \t   Deltaf\n'
    '#-------------------------------------------------------------------------------  \n'
    '  80 198 Hg    S    16.6 \t\t\t\t\t\t\t\t\t\t\n'
    '  90 230 Th    GA    6.10    0.95   MA    6.80    0.70    0.832\n'
    '  90 231 Th    GA    6.00    0.80   MA    6.80    0.55\t  0.830\n'
    '  92 235 U     GA    4.85    0.60   MA    6.20    1.45    0.803\n'
    '\t\t\t\t\t\t\t\t\t\t\t\t\t    \t\t    \n'
    'a12341234aaXXXXaa12345678\t\t\t\t\t\t\t    \t\t    \n'
    'The corresponding fortran format is (a1,2i4,1X,a2,4X,f8.2,f4.1,f8.2),3x,f8.2,f4.1,f8.2)\n'
)


def _raw_empire(path):
    """Independent whitespace-token parse of an EMPIRE barrier file.

    Data rows have 5 tokens (Z A symbol symmetry Va) or 10 tokens (Z A symbol
    symmetry Va hwa Symb Vb hwb Deltaf). Anything else is not a data row.
    """
    rows = {}
    with open(path, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            if line.lstrip().startswith('#') or not line.strip():
                continue
            tokens = line.split()
            if len(tokens) not in (5, 10) or not (tokens[0].isdigit() and tokens[1].isdigit()):
                continue
            row = {'symmetry': tokens[3], 'Va': float(tokens[4]),
                   'hwa': None, 'Symb': None, 'Vb': None, 'hwb': None, 'Vc': None, 'Deltaf': None}
            if len(tokens) == 10:
                row.update(hwa=float(tokens[5]), Symb=tokens[6], Vb=float(tokens[7]),
                           hwb=float(tokens[8]), Deltaf=float(tokens[9]))
            rows[(int(tokens[0]), int(tokens[1]))] = row
    return rows


def _empire_rows(data):
    return {(n.Z, n.A): {key: entry[key] for key in
                         ('symmetry', 'Va', 'hwa', 'Symb', 'Vb', 'hwb', 'Vc', 'Deltaf')}
            for n, entry in data.items()}


class TestEmpireBarrierReader:

    def test_reads_curvature_columns_whole(self, tmp_path):
        """hwa 0.95 must not be cut to 0.9, and the number after a tab must survive."""
        path = tmp_path / 'empire-sample.dat'
        path.write_text(_EMPIRE_SAMPLE)

        data = empire.read_ascii_file(str(path))
        th230 = data[Nuclide(Z=90, A=230)]
        assert (th230['symmetry'], th230['Va'], th230['hwa']) == ('GA', 6.10, 0.95)
        assert (th230['Symb'], th230['Vb'], th230['hwb'], th230['Vc'], th230['Deltaf']) == (
            'MA', 6.80, 0.70, None, 0.832)
        th231 = data[Nuclide(Z=90, A=231)]
        assert (th231['hwb'], th231['Vc'], th231['Deltaf']) == (0.55, None, 0.830)

    def test_barrier_only_row_leaves_other_columns_empty(self, tmp_path):
        path = tmp_path / 'empire-sample.dat'
        path.write_text(_EMPIRE_SAMPLE)

        hg198 = empire.read_ascii_file(str(path))[Nuclide(Z=80, A=198)]
        assert (hg198['symmetry'], hg198['Va']) == ('S', 16.6)
        assert all(hg198[key] is None for key in ('hwa', 'Symb', 'Vb', 'hwb', 'Vc', 'Deltaf'))

    def test_format_legend_is_not_a_nucleus(self, tmp_path):
        """The legend line a12341234aaXXXX... must not become Nuclide(123, 123)."""
        path = tmp_path / 'empire-sample.dat'
        path.write_text(_EMPIRE_SAMPLE)

        data = empire.read_ascii_file(str(path))
        assert {(n.Z, n.A) for n in data} == {(80, 198), (90, 230), (90, 231), (92, 235)}

    def test_earlier_release_layout_keeps_third_barrier_and_marked_rows(self, tmp_path):
        """The January 2025 release has a third barrier (Vc) and Deltaf in separate
        columns and marks third-barrier rows with '*' in column 0. Rows copied
        from that file (still present in some mixed RIPL-4 trees)."""
        path = tmp_path / 'empire-2025.dat'
        path.write_text(
            '  90 230 Th    S     6.10    0.95   MA    6.80    0.70          0.832\n'
            '* 90 233 Th    S     5.82    1.00   MA    6.35    1.30    6.45  0.806\n'
        )

        data = empire.read_ascii_file(str(path))

        th230 = data[Nuclide(Z=90, A=230)]
        assert (th230['hwa'], th230['Vc'], th230['Deltaf']) == (0.95, None, 0.832)
        th233 = data[Nuclide(Z=90, A=233)]
        assert (th233['Vb'], th233['hwb'], th233['Vc'], th233['Deltaf']) == (6.35, 1.30, 6.45, 0.806)
        saved = tmp_path / 'empire-2025-saved.dat'
        empire.load(file_path=str(path)).save(str(saved))
        assert _empire_rows(empire.read_ascii_file(saved)) == _empire_rows(data)

    def test_round_trip_through_the_writer(self, tmp_path):
        source = tmp_path / 'empire-sample.dat'
        source.write_text(_EMPIRE_SAMPLE)
        db = empire.load(file_path=str(source))

        saved = tmp_path / 'empire-saved.dat'
        db.save(str(saved))

        assert _empire_rows(empire.read_ascii_file(str(saved))) == \
            _empire_rows(empire.read_ascii_file(str(source)))
        assert _empire_rows(empire.read_ascii_file(str(saved))) == _raw_empire(source)
        assert all(not line.startswith('*') for line in saved.read_text().splitlines())

    def test_every_row_of_the_source_file(self, ripl_path):
        source = os.path.join(ripl_path, 'fission', 'empirical-barriers-new-EMPIRE.dat')
        raw = _raw_empire(source)
        read = _empire_rows(empire.read_ascii_file(source))

        assert set(read) == set(raw), (
            f'only in riplpy: {sorted(set(read) - set(raw))}; only in raw: {sorted(set(raw) - set(read))}')
        different = [key for key in raw if raw[key] != read[key]]
        assert not different, (
            f'{len(different)} of {len(raw)} rows differ; first: {different[0]} '
            f'raw={raw[different[0]]} riplpy={read[different[0]]}')


# ---------------------------------------------------------------------------
# Myers-Swiatecki and Mengoni-Nakajima shell corrections
# ---------------------------------------------------------------------------

# Rows copied from densities/shellcor-ms.dat. 18O and 20O have beta4 = -0.108.
_MS_SAMPLE = (
    '#     Myers-Swiatecki shell corrections \n'
    '#  Z   A El     Shell   Defcor  bet2  bet4\n'
    '#               [MeV]    [MeV]\n'
    '#========================================== \n'
    '   8  16 O    -3.974     .007  .021 -.108\n'
    '   8  17 O     -.892     .199  .107  .075\n'
    '   8  18 O     2.088     .008  .021 -.108\n'
    '   8  20 O     3.330     .000  .003 -.108\n'
)


def _raw_ms(path):
    """Independent whitespace parse of shellcor-ms.dat: {(Z, A): (shell, corr, beta2, beta4)}."""
    rows = {}
    with open(path, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            if line.startswith('#') or not line.strip():
                continue
            tokens = line.split()
            assert len(tokens) == 7, line
            rows[(int(tokens[0]), int(tokens[1]))] = tuple(float(t) for t in tokens[3:])
    return rows


def _ms_rows(db):
    return {(n.Z, n.A): (e.shell, e.corr, e.beta2, e.beta4) for n, e in db.data.items()}


class TestShellCorrectionMS:

    def test_negative_beta4_keeps_its_sign(self, tmp_path):
        path = tmp_path / 'shellcor-ms.dat'
        path.write_text(_MS_SAMPLE)

        db = densities.shell_corr.load_ms(file_path=str(path))

        assert db.get(Nuclide(Z=8, A=18)).beta4 == -0.108
        assert db.get(Nuclide(Z=8, A=17)).beta4 == 0.075

    def test_synthetic_rows_match_raw_parse(self, tmp_path):
        path = tmp_path / 'shellcor-ms.dat'
        path.write_text(_MS_SAMPLE)
        assert _ms_rows(densities.shell_corr.load_ms(file_path=str(path))) == _raw_ms(path)

    def test_round_trip_through_the_writer(self, tmp_path):
        path = tmp_path / 'shellcor-ms.dat'
        path.write_text(_MS_SAMPLE)
        db = densities.shell_corr.load_ms(file_path=str(path))

        saved = tmp_path / 'saved.dat'
        db.save(str(saved))

        assert _raw_ms(saved) == _raw_ms(path)
        assert _ms_rows(densities.shell_corr.load_ms(file_path=str(saved))) == _raw_ms(path)

    def test_every_row_of_the_source_file(self, ripl_path):
        source = os.path.join(ripl_path, 'densities', 'shellcor-ms.dat')
        raw = _raw_ms(source)
        read = _ms_rows(densities.shell_corr.load_ms(directory=ripl_path))

        assert set(read) == set(raw)
        different = [key for key in raw if raw[key] != read[key]]
        assert not different, (
            f'{len(different)} of {len(raw)} rows differ; first: {different[0]} '
            f'raw={raw[different[0]]} riplpy={read[different[0]]}')

    def test_written_file_round_trips_every_row(self, ripl_path, tmp_path):
        db = densities.shell_corr.load_ms(directory=ripl_path)
        saved = tmp_path / 'ms-saved.dat'
        db.save(str(saved))
        source = os.path.join(ripl_path, 'densities', 'shellcor-ms.dat')
        assert _raw_ms(saved) == _raw_ms(source)


# ---------------------------------------------------------------------------
# RIPL-3 p-wave resonance spacings printed as a dash
# ---------------------------------------------------------------------------

# Rows copied from RIPL-3 resonances/resonances1.dat. The spacing of 99Tc is
# not reported; only its strength function is.
_PWAVE_SAMPLE = (
    ' 13 Al  27  2.5   7.725  2.75E+01  2.50E+00   2.1   0.4   2500  1000  07I\n'
    ' 43 Tc  99  4.5   6.764  -         -          5.3   0.5               04I  \n'
)


class TestUnreportedResonanceSpacing:

    def test_a_dash_is_missing_and_not_a_zero_spacing(self, tmp_path):
        source = tmp_path / 'resonances1.dat'
        source.write_text(_PWAVE_SAMPLE)

        db = resonances.pwave.load(file_path=str(source))

        technetium = db.get(Nuclide(Z=43, A=99))
        assert (technetium.D, technetium.Derr) == (None, None)
        assert (technetium.Str, technetium.Serr) == (5.3, 0.5)
        aluminum = db.get(Nuclide(Z=13, A=27))
        assert (aluminum.D, aluminum.Derr) == pytest.approx((27_500, 2_500))

    def test_the_missing_spacing_survives_saving(self, tmp_path):
        source = tmp_path / 'resonances1.dat'
        source.write_text(_PWAVE_SAMPLE)
        for layout in ('ripl3', 'ripl4'):
            saved = tmp_path / f'{layout}.dat'
            resonances.pwave.load(file_path=str(source)).save(str(saved), format=layout)
            again = resonances.pwave.load(file_path=str(saved)).get(Nuclide(Z=43, A=99))
            assert (again.D, again.Derr, again.Str) == (None, None, 5.3)


# ---------------------------------------------------------------------------
# Optical-model deformations reported by several sources for one level
# ---------------------------------------------------------------------------

# Rows copied from optical/om-data/om-deformations.dat.
_DEFORMATION_SAMPLE = (
    '   6  12 C    4.438900  2.0  1 2   0.600000  JENDL-3.2   \n'
    '   6  12 C    4.438910  2.0  1 2   0.582000  Raman2      \n'
    '   6  12 C    9.641000  3.0 -1 3   0.400000  JENDL-3.2   \n'
    '   6  12 C    9.641000  3.0 -1 3   0.831482  Kibedi      \n'
    '   8  16 O    6.130000  3.0 -1 3   0.728519  Kibedi      \n'
)


def _raw_deformations(path):
    """Independent whitespace parse: [(Z, A, Ex, L, beta, reference), ...]."""
    rows = []
    with open(path, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            if line.startswith('#') or not line.strip():
                continue
            left, right = line[:32].split(), line[32:].split(None, 1)
            rows.append((int(left[0]), int(left[1]), float(left[3]), int(left[-1]),
                         float(right[0]), right[1].strip()))
    return rows


def _deformation_rows(entries):
    return [(e.Z, e.A, e.Ex, e.L, e.beta, e.reference) for e in entries]


class TestDeformationSources:

    @pytest.fixture
    def db(self, tmp_path):
        path = tmp_path / 'om-deformations.dat'
        path.write_text(_DEFORMATION_SAMPLE)
        return optical.deformations.load(file_path=str(path))

    def test_every_source_of_a_level_is_available(self, db):
        assert [(e.beta, e.reference) for e in db.get_fits((6, 12, 9.641, 3))] == [
            (0.4, 'JENDL-3.2'), (0.831482, 'Kibedi')]
        # The lookup of one value keeps returning the first source row.
        assert db.get(6, 12, 9.641, 3).reference == 'JENDL-3.2'

    def test_a_level_collects_sources_with_rounded_energies(self, db):
        """Sources print the same level at 4.438900 and 4.438910 MeV."""
        assert [e.reference for e in db.get_all(6, 12, Ex=4.439, L=2)] == ['JENDL-3.2', 'Raman2']
        assert len(db.get_all(6, 12)) == 4
        assert db.get_all(6, 12, Ex=5.0) == []

    def test_lists_filters_and_exports_keep_every_source(self, db, tmp_path):
        assert len(db.get_for_nucleus(6, 12)) == 4
        assert len(db.filter_octupole().get_for_nucleus(6, 12)) == 2
        assert len(db.filter_by_element(6).get_for_nucleus(6, 12)) == 4
        assert [e.beta for e in db.filter(reference='Kibedi').get_all(6, 12)] == [0.831482]
        assert len(db.filter(lambda e: e.beta > 0.8).data) == 1
        assert len(db.filter(Z=8, L=3).data) == 1
        assert len(db.filter_by_range('beta', min_val=0.7).get_all(6, 12)) == 1
        assert len(db.to_list()) == 5
        assert len(db.to_list(all_fits=False)) == 4

    def test_top_level_function_returns_every_source(self, db, monkeypatch):
        import riplpy
        monkeypatch.setattr(optical.db, 'deformations', db, raising=False)
        assert [e.reference for e in riplpy.get_deformations(6, 12, Ex=9.641, L=3)] == ['JENDL-3.2', 'Kibedi']
        assert riplpy.get_deformations(82, 208) == []

    def test_every_row_of_the_source_file(self, ripl_path):
        raw = _raw_deformations(os.path.join(ripl_path, 'optical', 'om-data', 'om-deformations.dat'))
        db = optical.deformations.load(directory=ripl_path)
        read = [e for key in db.data for e in db.get_fits(key)]
        assert sorted(_deformation_rows(read)) == sorted(raw)


# ---------------------------------------------------------------------------
# Coupled-channel levels of the rigid-soft and soft deformed rotor models
# ---------------------------------------------------------------------------

def _isotope(parse, header, hamiltonian, level):
    return parse(iter(['1', header, *hamiltonian, level]))[0].levels[0]


_HAMILTONIAN = ['1 1 1 1 1 1', '1 1 1 1 1 1', '1 1 1 1 1']


class TestCoupledChannelLevelColumns:
    """Column meanings follow OMIN30 in optical/om-summary-2026/om_retrieve.f."""

    def test_rigid_soft_level_has_four_integers_before_the_deformation(self):
        """Potential 2412, 238U: the fourth integer is a filler zero."""
        level = _isotope(coupled_channel.parse_rigid_soft_isotopes,
                         '92 238 1 8 6 .0 2.300E-01 6.000E-02 -6.400E-03', [],
                         '  1.06030000    2.0   1 4 0 4 0  0.020   1.0')
        assert (level.ko, level.nca, level.numb) == (4, 0, 4)
        assert (level.defv, level.defr) == (0.02, 1.0)

    def test_soft_deformed_level_with_twelve_columns(self):
        """Potential 2421, 232Th."""
        level = _isotope(coupled_channel.parse_soft_deformed_isotopes,
                         '90 232 1 8 6 .0 0.2 0.1 0.0', _HAMILTONIAN,
                         ' .7144200-00     1   -1 0 0 1     0.000 1.0     1 0 0 1')
        assert (level.ko, level.nca, level.numb, level.defv, level.defr) == (0, 0, 1, 0.0, 1.0)
        assert (level.ntu, level.nnb, level.nng, level.nno) == (1, 0, 0, 1)

    def test_soft_deformed_level_without_deformation_columns(self):
        """Potential 2420 leaves the two deformation columns out for some isotopes."""
        level = _isotope(coupled_channel.parse_soft_deformed_isotopes,
                         '92 233 1 8 6 2.5 0.2 0.1 0.0', _HAMILTONIAN,
                         ' .3000000-00   2.5   -1 5 0 3     1 0 0 2')
        assert (level.ko, level.nca, level.numb, level.defv, level.defr) == (5, 0, 3, None, None)
        assert (level.ntu, level.nnb, level.nng, level.nno) == (1, 0, 0, 2)

    def test_unknown_column_count_is_refused(self):
        with pytest.raises(ValueError, match='level'):
            _isotope(coupled_channel.parse_rigid_soft_isotopes,
                     '92 238 1 8 6 .0 0.2 0.1 0.0', [], '1.0603 2.0 1 4 0 4')

    def test_every_level_of_the_source_file(self, ripl_path):
        path = os.path.join(ripl_path, 'optical', 'om-summary-2026', 'om-parameter-u.dat')
        with open(path, encoding='utf-8', errors='replace') as fp:
            blocks = re.split(r'^\+{20,}.*$', fp.read().replace('\r', ''), flags=re.M)
        raw = {}
        for block in blocks:
            lines = block.strip('\n').split('\n')
            if len(lines) < 11 or lines[10].split()[0] not in ('4', '5'):
                continue
            for tokens in map(str.split, lines[11:]):
                if len(tokens) < 9 or tokens[2] not in ('1', '+1', '-1'):
                    continue
                deformation = {9: tokens[7:9], 10: None, 12: tokens[6:8]}[len(tokens)]
                soft = tokens[-4:] if len(tokens) > 9 else [0, 0, 0, 0]
                raw.setdefault(int(lines[0].split()[0]), []).append((
                    *map(int, tokens[3:6]), *(map(float, deformation) if deformation else (None, None)),
                    *map(int, soft)))

        db = optical.omp.load(directory=ripl_path)
        read = {
            iref: [(e.ko, e.nca, e.numb, e.defv, e.defr, e.ntu, e.nnb, e.nng, e.nno)
                   for isotope in omp.isotopes for e in isotope.levels]
            for iref, omp in db.data.items() if omp.flags.imodel in (4, 5)
        }
        assert sum(map(len, raw.values())) == 512
        assert read == raw


# ---------------------------------------------------------------------------
# Meaning of the strength coefficients pot(22) to pot(25)
# ---------------------------------------------------------------------------

def _strength(**coefficients):
    values = [0.0] * 25
    for name, value in coefficients.items():
        values[int(name[1:]) - 1] = value
    return optical.core.PotentialStrength(values)


class TestStrengthForms:

    def test_fermi_energy_includes_the_mass_term(self):
        """Koning-Delaroche neutrons: EF = -11.2814 + 0.02646 A."""
        strength = _strength(k18=-11.2814, k19=0.02646, k24=1.0)
        assert strength.fermi_energy is None
        assert strength.fermi_energy_at(208) == pytest.approx(-5.77772)

    def test_constant_and_unspecified_fermi_energies(self):
        assert _strength(k18=-6.2).fermi_energy == -6.2
        assert _strength(k18=-6.2).fermi_energy_at(238) == -6.2
        assert _strength().fermi_energy is None
        # om_retrieve.f then derives EF from separation energies, even if
        # pot(19) is set.
        assert _strength(k19=0.02).fermi_energy_at(238) is None

    def test_only_one_form_applies(self):
        """om_retrieve.f tests pot(24), then pot(23), then pot(22)."""
        koning = _strength(k22=1.65, k23=56.0, k24=1.0)
        assert (koning.is_koning_form, koning.is_varner_form, koning.is_smith_form) == (True, False, False)
        varner = _strength(k22=1.0, k23=1.0)
        assert (varner.is_varner_form, varner.is_smith_form) == (True, False)
        assert _strength(k22=1.0).is_smith_form

    def test_coulomb_shift_does_not_select_a_form(self):
        """Potential 4108: pot(25) is set but the standard form applies."""
        assert _strength(k2=-0.32, k25=0.84).energy_dep == -0.32
        assert _strength(k2=-0.32, k24=1.0).energy_dep is None

    def test_koning_delaroche_lead_fermi_energy(self, ripl_path):
        omp = optical.omp.load(directory=ripl_path).get(2405)
        assert omp.components[0].energy_ranges[0].strength.fermi_energy_at(208) == pytest.approx(-5.77772)


# ---------------------------------------------------------------------------
# Citations of optical-model potentials
# ---------------------------------------------------------------------------

_INDEX_HEADER = 'Lib.  Inc.  Model   Disp  Rel Z-Range  A-Range    E-Range    Ref.   First \n'


def _write_pair(root, folder, names, number):
    directory = root / 'optical' / folder
    directory.mkdir(parents=True)
    (directory / names[0]).write_text(
        _INDEX_HEADER
        + f'2405   n    spher.    no   yes  13-83   27-209    .0-200.0  {number:4d}  A.J.Koning\n')
    (directory / names[1]).write_text(
        '                       REFERENCES\n\n'
        ' 14.  F.D.Becchetti,Jr. and G.W.Greenlees, Phys. Rev. 182, 1190 (1969)\n'
        ' 99.  A.J.Koning and J.P.Delaroche, Nucl.Phys. A713 (2003) 231\n')


class TestPotentialCitations:
    """The two RIPL-4 index files number their references differently. Only
    om-summary-2026/omp-index.txt matches a published reference list."""

    @pytest.fixture(autouse=True)
    def separate_accessor(self, monkeypatch):
        from riplpy.db import _DbAccessor
        monkeypatch.setattr(optical, 'db', _DbAccessor())

    def test_index_and_references_come_from_the_matching_files(self, tmp_path):
        _write_pair(tmp_path, 'om-data', ('om-index.txt', 'om-references.txt'), 14)
        _write_pair(tmp_path, 'om-summary-2026', ('omp-index.txt', 'references'), 99)
        index = optical.index.load(directory=str(tmp_path))
        references = optical.references.load(directory=str(tmp_path))
        assert 'Koning' in references.get(index.get(2405).ref_num).citation
        assert index.unmatched_references(references) == []

    def test_a_mismatched_pair_is_reported(self, tmp_path):
        """A tree without om-summary-2026 still loads, with a warning."""
        _write_pair(tmp_path, 'om-data', ('om-index.txt', 'om-references.txt'), 14)
        with pytest.warns(UserWarning, match='1 of 1 .*reference number'):
            optical.load(directory=str(tmp_path))
        assert optical.db.index.unmatched_references(optical.db.references) == [2405]

    @pytest.mark.parametrize('names', [('om-summary-2026/omp-index.txt', 'om-data/om-references.txt'),
                                       ('om-data/om-index.txt', 'om-summary-2026/references')])
    def test_halves_of_different_pairs_are_not_combined(self, tmp_path, names):
        """A reference number means nothing in the other bibliography."""
        from riplpy import QueryError, RiplLibrary
        _write_pair(tmp_path, 'om-data', ('om-index.txt', 'om-references.txt'), 14)
        _write_pair(tmp_path, 'om-summary-2026', ('omp-index.txt', 'references'), 99)
        for path in (tmp_path / 'optical').rglob('om*/*'):
            if f'{path.parent.name}/{path.name}' not in names:
                path.unlink()
        optical.load(directory=str(tmp_path))
        assert 2405 in optical.db.index.data and not hasattr(optical.db, 'references')
        library = RiplLibrary.open(tmp_path, version='ripl4')
        assert library.query('optical.index', identifier=2405)['source']['file'].endswith(names[0])
        assert library.describe_dataset('optical.references')['status'] == 'missing_file'
        with pytest.raises(QueryError, match='No source file'):
            library.query('optical.references')

    def test_index_entries_without_a_potential_are_reported(self, ripl_path, tmp_path):
        """om-data/om-parameter-u.dat lacks three potentials of the 2026 index."""
        for folder, name in (('om-summary-2026', 'omp-index.txt'), ('om-summary-2026', 'references'),
                             ('om-data', 'om-parameter-u.dat')):
            (tmp_path / 'optical' / folder).mkdir(parents=True, exist_ok=True)
            os.symlink(os.path.join(ripl_path, 'optical', folder, name), tmp_path / 'optical' / folder / name)
        with pytest.warns(UserWarning, match='2417, 5417, 5420'):
            optical.load(directory=str(tmp_path))

    def test_potentials_index_and_citations_agree(self, ripl_path):
        from riplpy import RiplLibrary
        index = optical.index.load(directory=ripl_path)
        references = optical.references.load(directory=ripl_path)
        potentials = optical.omp.load(directory=ripl_path)
        assert index.unmatched_references(references) == []
        assert set(potentials.data) == set(index.data)
        # K = 1/2 of the W-183 ground-state band; om-data still prints 0.
        assert [isotope.bandk for isotope in potentials.get(610).isotopes if isotope.A == 183] == [0.5]
        files = {RiplLibrary.open(ripl_path).query(f'optical.{name}', limit=1)['source']['file'].rsplit('/', 1)[0]
                 for name in ('index', 'references', 'potentials')}
        assert files == {'optical/om-summary-2026'}
        assert 'Delaroche' in references.get(index.get(2405).ref_num).citation

    def test_loading_another_tree_does_not_keep_the_previous_index(self, tmp_path):
        _write_pair(tmp_path / 'one', 'om-summary-2026', ('omp-index.txt', 'references'), 99)
        (tmp_path / 'two').mkdir()
        optical.load(directory=str(tmp_path / 'one'))
        assert 2405 in optical.db.index.data
        optical.load(directory=str(tmp_path / 'two'))
        assert not hasattr(optical.db, 'index')


# ---------------------------------------------------------------------------
# Placeholders and a mislabeled column in the mass tables
# ---------------------------------------------------------------------------

# Rows copied from masses/mass-d1m.dat, mass-hfb27.dat and mass-ws4.dat.
_D1M_PLACEHOLDER = '  82 208 Pb 2   -21.749     0.001   -24.823   0.000   9.999\n'
_HFB27_PLACEHOLDER = '  14  58 Si 0                       153.045 -99.999 -99.999   0.000\n'
_WS4_BINDING = '  82 208 Pb 2   -21.749     0.001   -21.268 -1635.958  -0.002   0.002   0.000\n'
_EXPERIMENT_ONLY = '   1   2 H  2    13.136     0.000\n'


def _load_rows(module, path, *rows):
    path.write_text(''.join(rows))
    return module.load(file_path=str(path))


class TestMassTablePlaceholders:

    def test_d1m_radius_placeholder_is_not_a_radius(self, tmp_path):
        """9.999 fm is printed for 2217 nuclei from Z=5 to Z=110."""
        db = _load_rows(masses.d1m, tmp_path / 'd1m.dat', _D1M_PLACEHOLDER, _EXPERIMENT_ONLY)
        lead = db.get(Nuclide(Z=82, A=208))
        assert (lead.Mth, lead.beta20, lead.Rch) == (-24.823, 0.0, None)

    def test_hfb27_deformation_placeholder_is_not_a_deformation(self, tmp_path):
        db = _load_rows(masses.hfb27, tmp_path / 'hfb27.dat', _HFB27_PLACEHOLDER)
        silicon = db.get(Nuclide(Z=14, A=58))
        assert (silicon.Mth, silicon.beta20, silicon.beta40, silicon.Rch) == (153.045, None, None, None)

    def test_saving_writes_the_source_placeholders_back(self, tmp_path):
        for module, row in ((masses.d1m, _D1M_PLACEHOLDER), (masses.hfb27, _HFB27_PLACEHOLDER),
                            (masses.ws4, _WS4_BINDING)):
            saved = tmp_path / 'saved.dat'
            _load_rows(module, tmp_path / 'source.dat', row, _EXPERIMENT_ONLY).save(str(saved))
            rows = [line.split() for line in saved.read_text().splitlines() if not line.startswith('#')]
            assert rows == [row.split(), _EXPERIMENT_ONLY.split()]

    def test_ws4_binding_energy_is_not_a_shell_correction(self, tmp_path):
        """The column labeled Esh holds minus the binding energy in RIPL-4."""
        lead = _load_rows(masses.ws4, tmp_path / 'ws4.dat', _WS4_BINDING).get(Nuclide(Z=82, A=208))
        assert (lead.Esh, lead.Esh_column) == (None, -1635.958)

    @pytest.mark.parametrize('source, edited', [
        ('  -11.100', -7.0), ('  -11.100', None), ('-1635.958', -11.1)])
    def test_an_edited_ws4_shell_correction_is_saved(self, tmp_path, source, edited):
        db = _load_rows(masses.ws4, tmp_path / 'ws4.dat', _WS4_BINDING.replace('-1635.958', source))
        db.get(Nuclide(Z=82, A=208)).Esh = edited
        db.save(str(tmp_path / 'saved.dat'))
        assert masses.ws4.load(file_path=str(tmp_path / 'saved.dat')).get(Nuclide(Z=82, A=208)).Esh == edited

    def test_a_corrected_ws4_column_is_read_as_the_shell_correction(self, tmp_path):
        row = _WS4_BINDING.replace('-1635.958', '  -11.100')
        lead = _load_rows(masses.ws4, tmp_path / 'ws4.dat', row).get(Nuclide(Z=82, A=208))
        assert (lead.Esh, lead.Esh_column) == (-11.1, -11.1)

    def test_no_placeholder_remains_in_the_released_tables(self, ripl_path):
        d1m = masses.d1m.load(directory=ripl_path).data.values()
        assert max(e.Rch for e in d1m if e.Rch is not None) < 7
        assert sum(e.Mth is not None and e.Rch is None for e in d1m) == 2217
        hfb27 = masses.hfb27.load(directory=ripl_path).data.values()
        assert min(e.beta20 for e in hfb27 if e.beta20 is not None) > -1
        assert min(e.Rch for e in hfb27 if e.Rch is not None) > 2
        assert all(e.Esh is None for e in masses.ws4.load(directory=ripl_path).data.values())


# ---------------------------------------------------------------------------
# Column positions of saved level-density files
# ---------------------------------------------------------------------------

# Rows copied from densities/total/level-densities-egsm.dat (RIPL-4) and
# densities/level-densities-egsm.dat (RIPL-3).
_EGSM_ROWS = {
    'ripl4': '  12  25 Mg   .0  7.331    .48000E+03    .70000E+02   -.85000E-01    .33300E+00    .48004E+03'
             '     .0800  2.0126   .0678   1.855   1.085\n',
    'ripl3': '   9  20 F   0.5  6.601   0.16000E+03   0.40000E+02   0.14940E+01  0.1279  1.8513  0.0956  \n',
}


def _tokens_by_column(line):
    """Map the column where each token ends to its value."""
    values = {}
    for token in re.finditer(r'\S+', line):
        try:
            values[token.end()] = float(token.group())
        except ValueError:
            values[token.end()] = token.group()
    return values


def _tab_block(Z, A, symbol, parity, labels, rows):
    """Lay out one block as in the published zXXX.tab files."""
    title = f'*  Z={Z:3d} A={A:3d}: {parity}-Parity Spin-dependent Level Density [MeV-1] for {symbol:2s}{A:3d}  *'
    edge = ' ' * 20 + '*' * len(title) + '\n'
    return edge + ' ' * 20 + title + '\n' + edge + labels + ''.join(rows) + '\n'


# Title and first rows of 160Dy, cut to three spins.
_TAB_LABELS = ' U[MeV]  T[MeV]  NCUMUL   RHOOBS   RHOTOT     J=00     J=01     J=02\n'
_TAB_ROWS = (
    '   0.25  0.256  1.00E+00 1.46E+00 3.31E+00 1.00E+00 0.00E+00 4.63E-01\n',
    '   0.50  0.362  1.00E+00 4.63E-01 2.31E+00 0.00E+00 0.00E+00 4.63E-01\n',
)


class TestLevelDensityWriters:

    @pytest.mark.parametrize('release', ['ripl4', 'ripl3'])
    def test_egsm_row_keeps_its_columns(self, tmp_path, release):
        source, saved = tmp_path / 'source.dat', tmp_path / 'saved.dat'
        source.write_text(_EGSM_ROWS[release])
        densities.egsm.load(file_path=str(source)).save(str(saved))
        row = saved.read_text().splitlines()[-1]
        assert _tokens_by_column(row) == _tokens_by_column(_EGSM_ROWS[release])

    def test_every_egsm_row_keeps_its_columns(self, ripl_path, tmp_path):
        source = os.path.join(ripl_path, 'densities', 'total', 'level-densities-egsm.dat')
        saved = tmp_path / 'saved.dat'
        densities.egsm.load(directory=ripl_path).save(str(saved))
        with open(source) as before, open(saved) as after:
            raw, written = ([_tokens_by_column(line) for line in fp if line.strip() and line[0] != '#']
                            for fp in (before, after))
        assert written == raw

    def test_spin_dependent_table_is_written_as_published(self, tmp_path):
        source, saved = tmp_path / 'z066.tab', tmp_path / 'saved.tab'
        source.write_text(''.join(
            _tab_block(66, 160, 'DY', parity, _TAB_LABELS, _TAB_ROWS) for parity in ('Positive', 'Negative')))
        densities.qrpabe.load(file_path=str(source)).save(str(saved))
        assert saved.read_text().split('\n') == source.read_text().split('\n')

    @pytest.mark.parametrize('model', ['bsk14-comb', 'bskg3-comb', 'qrpabe', 'thfb-comb'])
    def test_released_tables_keep_their_columns(self, ripl_path, tmp_path, model):
        source = os.path.join(ripl_path, 'densities', 'total', model, 'z012.tab')
        saved = tmp_path / 'saved.tab'
        getattr(densities, model.replace('-', '_')).load(file_path=source).save(str(saved))
        with open(source) as before, open(saved) as after:
            raw, written = ([line.rstrip() for line in fp if re.match(r' *(\d|U\[)', line)]
                            for fp in (before, after))
        assert len(raw) > 100
        assert written == raw


class TestDensityLookup:

    @pytest.fixture
    def entry(self, tmp_path):
        path = tmp_path / 'z066.tab'
        path.write_text(_tab_block(66, 160, 'DY', 'Positive', _TAB_LABELS, _TAB_ROWS))
        return densities.qrpabe.load(file_path=str(path)).get(Nuclide(Z=66, A=160))

    def test_nearest_grid_point_is_used_inside_the_table(self, entry):
        assert entry.positive_parity.get_density_at_energy(0.45)['U'] == 0.5
        assert entry.get_total_density(0.25, parity=1) == 1.46

    @pytest.mark.parametrize('energy', [0.1, 8.0, -1.0, float('nan'), float('inf')])
    def test_energy_outside_the_table_is_refused(self, entry, energy):
        with pytest.raises(ValueError, match='0.25 to 0.5 MeV'):
            entry.get_total_density(energy, parity=1)


# ---------------------------------------------------------------------------
# Inserting a discrete level
# ---------------------------------------------------------------------------

class TestInsertLevel:

    @pytest.fixture
    def db(self):
        level, gamma = levels.core.DiscreteLevelInfo, levels.core.DiscreteGamma
        db = levels.discrete.Database()
        n = Nuclide(Z=26, A=56)
        db.data[n] = levels.discrete.LevelEntry(
            n, [level(energy=e, spin=0.0, parity=1, jflag='', unc='', jpistr='') for e in (0.0, 0.8468, 2.0851)],
            {2: [gamma(1, 0.8468, 1.0, 1.0, 0.0)], 3: [gamma(2, 1.2383, 1.0, 1.0, 0.0)]},
            [3, 2, 11.2, 10.2])
        return db

    @staticmethod
    def _transitions(entry):
        return {(entry.levels[source - 1].energy, entry.levels[g.to_level_index].energy): g.energy
                for source, gammas in entry.gammas.items() for g in gammas}

    @pytest.mark.parametrize('energy, position', [(0.5, 1), (1.5, 2), (2.0, 2), (3.0, 3)])
    def test_gamma_rays_stay_with_their_levels(self, db, tmp_path, energy, position):
        n = Nuclide(Z=26, A=56)
        before = self._transitions(db.data[n])
        new = levels.core.DiscreteLevelInfo(energy=energy, spin=2.0, parity=1, jflag='', unc='', jpistr='')
        db.insert_level(n, new)

        entry = db.data[n]
        assert entry.levels[position] is new
        assert entry.level_energies == sorted(entry.level_energies)
        assert self._transitions(entry) == before
        # The completeness limits are level numbers and follow their levels.
        assert entry.extras[:2] == [3 + (position < 3), 2 + (position < 2)]

        saved = tmp_path / 'z026.dat'
        db.save(str(saved))
        again = levels.discrete.Database()
        again.load(str(saved))
        assert self._transitions(again.data[n]) == before

    def test_a_level_at_a_known_energy_is_replaced(self, db):
        n = Nuclide(Z=26, A=56)
        new = levels.core.DiscreteLevelInfo(energy=0.8468, spin=2.0, parity=1)
        db.insert_level(n, new)
        assert db.data[n].levels[1] is new and db.data[n].num_levels == 3

    def test_a_new_nuclide_can_be_saved_and_read(self, db, tmp_path):
        n = Nuclide(Z=26, A=80)
        db.insert_level(n, levels.core.DiscreteLevelInfo(
            energy=0.0, spin=0.0, parity=1, jflag='', unc='', jpistr='0+'))
        saved = tmp_path / 'z026.dat'
        db.save(str(saved))
        again = levels.discrete.Database()
        again.load(str(saved))
        assert again.data[n].level_energies == [0.0]


@pytest.mark.parametrize('line', [
    '  26  56 Fe   1.25000 1.250E+00 1.250E+00', '  26  56 Fe   1.25000', '  26', '', '\n',
    '  26  56 Fe       125 1.250E+00 1.250E+00',  # decimal point implied by the format
    '  26  56 Fe   1.25000   1.25000   1.25000',  # the scale factor applies without an exponent
    '  26  56 Fe   1.25000 1.250D+00   1.250+1',  # other ways to write an exponent
    '  26  5 6Fe   1 .2500 1.250E+00 1.250E+00',  # blanks inside a number
    '  -6  +6 Fe  -1.25000 1.250E+00         .',
])
def test_fast_record_reader_follows_the_fortran_rules(line):
    import fortranformat
    reader = fortranformat.FortranRecordReader('(2i4,1x,a2,f10.5,1p,2e10.3)')
    assert _db.read_fortran_record(reader, line) == _db._read_any_record(reader, line)


def test_fast_record_reader_refuses_text_in_a_number():
    import fortranformat
    reader = fortranformat.FortranRecordReader('(2i4)')
    with pytest.raises(ValueError):
        _db.read_fortran_record(reader, '  26  Fe')


@pytest.mark.parametrize('blank', ['\n', '   \n', '\r\n'])
@pytest.mark.parametrize('position', ['first', 'last'])
def test_blank_lines_in_a_mass_table_are_ignored(tmp_path, blank, position):
    """A blank line used to stop the whole mass section from loading."""
    from riplpy.masses import frdm12
    row = '  26  56 Fe 2   -60.607     0.000   -60.530     0.130   0.117   0.000   0.030  -0.007\n'
    path = tmp_path / 'mass-frdm12.dat'
    path.write_text(row, newline='')
    expected = frdm12.read_ascii_file(str(path))
    assert len(expected) == 1
    path.write_text(blank + row if position == 'first' else row + blank, newline='')
    assert frdm12.read_ascii_file(str(path)) == expected
