# -*- coding: utf-8 -*-
"""Tests for the RIPLpy densities module.

Tests the reading and writing of nuclear level density data from RIPL-4.
"""

import os
import pytest
from pathlib import Path

import riplpy.densities as densities
import riplpy.fission as fission
from riplpy import RiplLibrary
from riplpy.collections import Nuclide
from riplpy.exceptions import RiplFileNotFoundError


def test_mk_shell_corrections_keep_published_precision(tmp_path):
    source = tmp_path / 'source.dat'
    source.write_text('           8           8  -5.25318000000000\n')
    db = densities.shell_corr.load_mk(file_path=str(source))
    assert db.get(Nuclide(Z=8, A=16)).shell == -5.25318

    saved = tmp_path / 'saved.dat'
    db.save(str(saved))
    assert saved.read_text().split()[:2] == ['8', '8']
    assert densities.shell_corr.load_mk(file_path=str(saved)).data == db.data


@pytest.mark.parametrize('model', ['bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb'])
def test_combinatorial_density_uses_level_counts(tmp_path, model):
    # Distinct RHOOBS and RHOTOT columns from the BSk14 Fe-57 table at 8 MeV.
    module = getattr(densities, model)
    directory = tmp_path / module.Database.local_data_dir
    directory.mkdir(parents=True)
    source = directory / 'z026.tab'
    source.write_text(
        '*  Z= 26 A= 57: Positive-Parity Spin-dependent Level Density\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=01/2\n'
        ' 8.00 1.00 0.00 921 8540 2.00\n'
        '*  Z= 26 A= 57: Negative-Parity Spin-dependent Level Density\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=01/2\n'
        ' 8.00 1.00 0.00 1730 16800 4.00\n'
    )
    entry = module.load_element(26, directory=str(tmp_path)).get(Nuclide(Z=26, A=57))
    assert entry.get_total_density(8.0) == 2651
    assert entry.get_total_density(8.0, parity=1) == 921
    assert entry.get_total_density(8.0, parity=-1) == 1730
    assert entry.negative_parity.rho_tot == [16800]
    for unknown in (0, '+', 2):
        with pytest.raises(ValueError, match='parity'):
            entry.get_total_density(8.0, parity=unknown)

    library = RiplLibrary.open(tmp_path, version='ripl4')
    dataset = library.dataset(f'densities.{model}')
    fields = dataset.describe()['fields']['positive_parity']['fields']
    assert fields['rho_obs']['description'] == 'Total level density [MeV^-1]'
    assert fields['rho_tot']['description'] == 'Total state density [MeV^-1]'


_DENSITY_ROWS = (
    ' U[MeV] T[MeV] NCUMUL  RHOOBS   RHOTOT   J=00     J=01\n'
    '  0.25  0.50  1.0E+00 1.0E+00 2.0E+00 3.0E+00 4.0E+00\n'
    '  0.50  0.50  1.0E+00 ******* 2.0E+00 3.0E+00 4.0E+00\n'
    '  0.75  0.50  1.0E+00 5.0E+00 6.0E+00 7.0E+00 8.0E+00\n'
    '  1.00  0.50  1.0E+00 5.0E+00 6.0E+00 7.0E+00\n')


@pytest.mark.parametrize('read', [
    lambda path: densities.hfb.read_ascii_file(path),
    lambda path: fission.nld_fis.read_ascii_file(path, 'Max1'),
], ids=['densities', 'fission'])
def test_rows_with_an_unreadable_value_are_dropped_whole(tmp_path, read):
    """Half of such a row was kept, which shifted the later densities by one energy."""
    path = tmp_path / 'z090.tab'
    path.write_text('*  Z= 90 A=230: Positive-Parity Spin-dependent Level Density '
                    'b2 = 0.66 b2 = 0.66 b30= 0.05 b40= 0.41 Icr= 25.48 *\n' + _DENSITY_ROWS)
    with pytest.warns(UserWarning, match=r'2 rows of .*z090\.tab'):
        block = read(str(path))[Nuclide(Z=90, A=230)]['positive_parity']
    columns = {name.lower().replace('_', ''): values for name, values in block.items() if isinstance(values, list)}
    assert columns['u'] == [0.25, 0.75]
    assert columns['rhoobs'] == [1.0, 5.0] and columns['rhotot'] == [2.0, 6.0]
    assert columns['rhoj'] == [[3.0, 4.0], [7.0, 8.0]]


def _bsfg_available(ripl_path):
    return os.path.exists(os.path.join(ripl_path, 'densities', 'level-densities-bfmeff.dat'))


def _ct_available(ripl_path):
    return os.path.exists(os.path.join(ripl_path, 'densities', 'level-densities-ctmeff.dat'))


def _hfb_available(ripl_path):
    return os.path.isdir(os.path.join(ripl_path, 'densities', 'total', 'level-densities-hfb'))


def _mk_available(ripl_path):
    return os.path.exists(os.path.join(ripl_path, 'densities', 'shellmengoninakajima.dat'))


class TestBSFG:
    """Tests for the Back-Shifted Fermi Gas level density database.

    BSFG data is not shipped in the public RIPL-4 github release, so these
    tests skip cleanly when the backing file is absent.
    """

    def test_load_from_directory(self, ripl_path):
        if not _bsfg_available(ripl_path):
            pytest.skip("BSFG data file (level-densities-bfmeff.dat) not present")
        db = densities.bsfg.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_get_entry(self, ripl_path):
        if not _bsfg_available(ripl_path):
            pytest.skip("BSFG data file (level-densities-bfmeff.dat) not present")
        db = densities.bsfg.load(directory=ripl_path)
        n = Nuclide(Z=26, A=56)
        if n in db.data:
            entry = db.get(n)
            assert entry is not None
            assert entry.n == n
            assert entry.ainf is not None

    def test_write_and_read_roundtrip(self, ripl_path, temp_output_dir):
        if not _bsfg_available(ripl_path):
            pytest.skip("BSFG data file (level-densities-bfmeff.dat) not present")
        db = densities.bsfg.load(directory=ripl_path)
        output_path = os.path.join(temp_output_dir, "test_bsfg.dat")
        db.save(output_path)
        db2 = densities.bsfg.load(file_path=output_path)
        for n in list(db.data.keys())[:10]:
            orig = db.get(n)
            new = db2.get(n)
            if orig.ainf is not None and new.ainf is not None:
                assert orig.ainf == pytest.approx(new.ainf, rel=1e-4)


class TestCT:
    """Tests for the Constant Temperature level density database.

    CT data is not shipped in the public RIPL-4 github release; these tests
    skip cleanly when the backing file is absent.
    """

    def test_load_from_directory(self, ripl_path):
        if not _ct_available(ripl_path):
            pytest.skip("CT data file (level-densities-ctmeff.dat) not present")
        db = densities.ct.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_has_temperature_parameters(self, ripl_path):
        if not _ct_available(ripl_path):
            pytest.skip("CT data file (level-densities-ctmeff.dat) not present")
        db = densities.ct.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            assert hasattr(entry, 'T')
            assert hasattr(entry, 'E0')


class TestEGSM:
    """Tests for the Enhanced Generalized Superfluid Model database."""

    def test_load_from_directory(self, ripl_path):
        """Test loading EGSM database from RIPL directory."""
        db = densities.egsm.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_get_level_density_parameter(self, ripl_path):
        """Test retrieving level density parameter 'a'."""
        db = densities.egsm.load(directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            # EGSM should have level density parameter 'a'
            assert hasattr(entry, 'a')


class TestEGSMNorm:
    """Tests for the EGSM normalization factors database."""

    def test_load_from_directory(self, ripl_path):
        """Test loading EGSM normalization database from RIPL directory."""
        db = densities.egsm_norm.load(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_normalization_factors_reasonable(self, ripl_path):
        """Test that normalization factors are close to 1.0."""
        db = densities.egsm_norm.load(directory=ripl_path)
        for ele, entry in db.data.items():
            # Normalization factors should be close to 1.0 (within ~20%)
            assert 0.5 < entry.factor < 1.5, f"Factor out of range for element {ele}"


class TestShellCorrections:
    """Tests for the shell correction databases."""

    def test_load_ms_from_directory(self, ripl_path):
        """Test loading Myers-Swiatecki shell corrections from RIPL directory."""
        db = densities.shell_corr.load_ms(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_load_mk_from_directory(self, ripl_path):
        """Test loading Mengoni-Nakajima shell corrections from RIPL directory."""
        if not _mk_available(ripl_path):
            pytest.skip("MK shell corrections (shellmengoninakajima.dat) not present")
        db = densities.shell_corr.load_mk(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_ms_shell_corrections_have_deformations(self, ripl_path):
        """Test that MS shell corrections include deformation parameters."""
        db = densities.shell_corr.load_ms(directory=ripl_path)
        for n, entry in list(db.data.items())[:10]:
            assert hasattr(entry, 'shell')
            assert hasattr(entry, 'beta2')
            assert hasattr(entry, 'beta4')

    def test_shell_corrections_reasonable_values(self, ripl_path):
        """Test that shell correction values are in reasonable range."""
        db = densities.shell_corr.load_ms(directory=ripl_path)
        for n, entry in list(db.data.items())[:50]:
            # Shell corrections typically -10 to +10 MeV
            assert -20 < entry.shell < 20, f"Shell correction out of range for {n}"


class TestHFBLevelDensities:
    """Tests for the HFB spin-dependent level density database.

    The level-densities-hfb directory is not in the public github release;
    skip when absent.
    """

    def test_load_element(self, ripl_path):
        if not _hfb_available(ripl_path):
            pytest.skip("HFB level-densities-hfb directory not present")
        db = densities.hfb.load_element(Z=26, directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0

    def test_has_positive_and_negative_parity(self, ripl_path):
        if not _hfb_available(ripl_path):
            pytest.skip("HFB level-densities-hfb directory not present")
        db = densities.hfb.load_element(Z=26, directory=ripl_path)
        for n, entry in list(db.data.items())[:5]:
            assert entry.positive_parity is not None or entry.negative_parity is not None
            if entry.positive_parity:
                assert len(entry.positive_parity.U) > 0
                assert len(entry.positive_parity.rho_tot) > 0

    def test_get_total_density(self, ripl_path):
        if not _hfb_available(ripl_path):
            pytest.skip("HFB level-densities-hfb directory not present")
        db = densities.hfb.load_element(Z=26, directory=ripl_path)
        n = Nuclide(Z=26, A=56)
        if n in db.data:
            entry = db.get(n)
            density = entry.get_total_density(5.0)
            assert density > 0

    def test_spin_dependent_densities(self, ripl_path):
        if not _hfb_available(ripl_path):
            pytest.skip("HFB level-densities-hfb directory not present")
        db = densities.hfb.load_element(Z=26, directory=ripl_path)
        for n, entry in list(db.data.items())[:3]:
            if entry.positive_parity:
                assert len(entry.positive_parity.rho_J) > 0
                assert len(entry.positive_parity.rho_J[0]) > 0


class TestCombinatorialLevelDensities:
    """Tests for the microscopic combinatorial level density databases
    (BSk14, BSkG3, QRPA-BE, T-HFB) shipped under densities/total/."""

    @pytest.mark.parametrize("module_name,Z", [
        ('bsk14_comb', 8),
        ('bskg3_comb', 8),
        ('qrpabe', 10),
        ('thfb_comb', 8),
    ])
    def test_load_element(self, ripl_path, module_name, Z):
        """Each model should load a single element directory of .tab files."""
        module = getattr(densities, module_name)
        db = module.load_element(Z=Z, directory=ripl_path)
        assert db is not None
        assert len(db.data) > 0
        # Confirm we got entries for the requested Z
        assert any(n.Z == Z for n in db.data)
        # Verify spin-dependent data is parsed
        entry = next(iter(db.data.values()))
        assert entry.positive_parity is not None or entry.negative_parity is not None

    @pytest.mark.parametrize("module_name", [
        'bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb',
    ])
    def test_load_all(self, ripl_path, module_name):
        """Each model should load thousands of nuclei across all elements."""
        module = getattr(densities, module_name)
        db = module.load_all(directory=ripl_path)
        assert db is not None
        assert len(db.data) > 100, f"{module_name} loaded only {len(db.data)} nuclei"


class TestDensityComparison:
    """Tests comparing different level density models."""

    def test_bsfg_and_ct_have_common_nuclei(self, ripl_path):
        """Test that BSFG and CT share common nuclei."""
        if not (_bsfg_available(ripl_path) and _ct_available(ripl_path)):
            pytest.skip("BSFG/CT data files not present in this RIPL release")
        bsfg = densities.bsfg.load(directory=ripl_path)
        ct = densities.ct.load(directory=ripl_path)
        common = set(bsfg.data.keys()) & set(ct.data.keys())
        assert len(common) > 50


class TestDensitiesSectionLoad:
    """Smoke test for ``riplpy.densities.load``."""

    def test_section_load_does_not_raise(self, ripl_path):
        """The section-level loader should tolerate missing legacy files."""
        densities.load(ripl_path)
        # EGSM and the combinatorial databases should always be present
        assert densities.db.egsm is not None
        assert densities.db.bsk14_comb is not None
        assert densities.db.bskg3_comb is not None
        assert densities.db.qrpabe is not None
        assert densities.db.thfb_comb is not None


def test_total_density_is_not_zero_when_a_block_is_missing():
    """An unreadable block used to count as zero levels."""
    from riplpy.densities.hfb import Entry, ParityData
    nucleus = Nuclide(Z=26, A=56)
    block = ParityData(U=[1.0], T=[1.0], Ncumul=[1.0], rho_obs=[2.0], rho_tot=[3.0], rho_J=[[2.0]])
    both = Entry(n=nucleus, positive_parity=block, negative_parity=block)
    assert both.get_total_density(1.0) == 4.0
    one = Entry(n=nucleus, positive_parity=block)
    assert one.get_total_density(1.0, parity=1) == 2.0
    for entry, parity in ((one, None), (one, -1), (Entry(n=nucleus), None)):
        with pytest.raises(ValueError, match='negative|positive'):
            entry.get_total_density(1.0, parity=parity)


def test_repeated_combinatorial_table_keeps_the_first(tmp_path):
    """thfb-comb/z097.tab prints Bk-282 twice, the second time in the place of Bk-292."""
    from riplpy.densities import thfb_comb
    from riplpy.densities.hfb import Entry, ParityData, write_ascii_file
    n = Nuclide(Z=97, A=282)
    paths = []
    for name, density in (('first', 2.0), ('second', 5.0)):
        block = ParityData(U=[1.0], T=[1.0], Ncumul=[1.0], rho_obs=[density], rho_tot=[density], rho_J=[[density]])
        paths.append(tmp_path / f'{name}.tab')
        write_ascii_file(str(paths[-1]), {n: Entry(n=n, positive_parity=block, negative_parity=block)})
    path = tmp_path / 'z097.tab'
    path.write_text(''.join(part.read_text() for part in paths))
    entry = thfb_comb.load(file_path=str(path)).get(n)
    assert entry.positive_parity.rho_obs == entry.negative_parity.rho_obs == [2.0]


# Two nuclei of the BSk-G3 combinatorial table in the published layout, with
# the title values of RIPL-4 densities/total/bskg3-comb/z094.tab and short rows.
_BSKG3_TITLE_VALUES = {212: ' b20= 0.14 b22= 0.05 b30= 0.00 b32= 0.00 Icr=  12.39',
                       213: ' b20=-0.12 b22= 0.00 b30= 0.10 b32= 0.00 Icr=   9.87'}


def _bskg3_block(A, parity, values):
    title = (f'*  Z= 94 A={A:3d}: {parity}-Parity Spin-dependent Level Density [MeV-1] for PU{A:3d}'
             f'{values}  *')
    border = '*' * len(title)
    rows = ''.join('%7.2f%7.3f ' % (u, t) + '%9.2E' * 5 % (n, 2.0 * n, 3.0 * n, n / 2, n / 4) + '\n'
                   for u, t, n in ((0.25, 0.383, 1.5), (0.5, 0.412, 3.25)))
    return (f'                    {border}\n                    {title}\n                    {border}\n'
            ' U[MeV]  T[MeV]  NCUMUL   RHOOBS   RHOTOT     J=00     J=01\n' + rows + '\n')


def _bskg3_file(tmp_path, values=_BSKG3_TITLE_VALUES):
    path = tmp_path / 'z094.tab'
    path.write_text(''.join(_bskg3_block(A, parity, values[A])
                            for A in sorted(values) for parity in ('Positive', 'Negative')))
    return path


def test_bskg3_titles_give_deformations_and_moment_of_inertia(tmp_path):
    db = densities.bskg3_comb.load(file_path=str(_bskg3_file(tmp_path)))
    pu212, pu213 = db.get(Nuclide(Z=94, A=212)), db.get(Nuclide(Z=94, A=213))
    assert (pu212.beta20, pu212.beta22, pu212.beta30, pu212.beta32, pu212.Icr) == (0.14, 0.05, 0.0, 0.0, 12.39)
    assert (pu213.beta20, pu213.beta30, pu213.Icr) == (-0.12, 0.10, 9.87)


def test_bskg3_writer_writes_the_published_titles(tmp_path):
    source = _bskg3_file(tmp_path)
    db = densities.bskg3_comb.load(file_path=str(source))
    written = tmp_path / 'written.tab'
    densities.bskg3_comb.Database.writer(str(written), db.data)
    assert written.read_bytes() == source.read_bytes()


def test_bskg3_edited_moment_of_inertia_changes_only_its_titles(tmp_path):
    source = _bskg3_file(tmp_path)
    db = densities.bskg3_comb.load(file_path=str(source))
    db.get(Nuclide(Z=94, A=213)).Icr = 10.5
    saved = tmp_path / 'saved.tab'
    db.save(str(saved))
    before, after = source.read_text().splitlines(), saved.read_text().splitlines()
    changed = [(a, b) for a, b in zip(before, after) if a != b]
    assert len(before) == len(after) and len(changed) == 2
    assert all('A=213' in b and 'b20=-0.12' in b and 'Icr=  10.50' in b for _, b in changed)
    assert densities.bskg3_comb.load(file_path=str(saved)).get(Nuclide(Z=94, A=213)).Icr == 10.5


def test_bskg3_unreadable_title_value_is_reported(tmp_path):
    from riplpy.exceptions import DamagedFileWarning
    values = {**_BSKG3_TITLE_VALUES, 213: _BSKG3_TITLE_VALUES[213].replace('   9.87', '*******')}
    with pytest.warns(DamagedFileWarning):
        db = densities.bskg3_comb.load(file_path=str(_bskg3_file(tmp_path, values)))
    assert db.get(Nuclide(Z=94, A=213)).Icr is None
    assert db.get(Nuclide(Z=94, A=213)).beta20 == -0.12


def test_only_bskg3_level_densities_have_title_values():
    from dataclasses import fields
    assert {'beta20', 'beta22', 'beta30', 'beta32', 'Icr'} <= {f.name for f in fields(densities.bskg3_comb.Database.entry)}
    for model in ('bsk14_comb', 'qrpabe', 'thfb_comb', 'hfb'):
        assert 'Icr' not in {f.name for f in fields(getattr(densities, model).Database.entry)}
