"""A release that the user chose is the only one whose tables are loaded."""
import pytest

import riplpy
from riplpy import library
from tests.test_damaged_files import SAMPLES

# Tables that only one release has, with a sample of each
ONLY = {
    'ripl4': {
        'masses.ame20': 'ame20', 'masses.bskg3': 'bskg3', 'masses.d1m': 'd1m', 'masses.frdm2012': 'frdm12',
        'masses.hfb27': 'hfb27', 'masses.ws4': 'ws4', 'masses.deformations': 'deformations',
        'densities.bsk14_comb': 'combinatorial density', 'densities.bskg3_comb': 'combinatorial density',
        'densities.qrpabe': 'combinatorial density', 'densities.thfb_comb': 'combinatorial density',
        'fission.bskg3_barriers': 'BSkG3 barriers', 'fission.d1m_barriers': 'D1M barriers',
        'fission.empire_barriers': 'EMPIRE barriers',
        'gamma.experiment_systematics_slo': 'dipole resonance systematics',
        'gamma.experiment_systematics_smlo': 'dipole resonance systematics'},
    'ripl3': {
        'masses.frdm1995': 'frdm95', 'masses.hfb14': 'hfb14', 'densities.bsfg': 'back-shifted Fermi gas',
        'densities.ct': 'constant-temperature density', 'densities.hfb': 'combinatorial density',
        'densities.shellcorr_mk': 'shell corrections, Mengoni-Nakajima', 'fission.hfb_barriers': 'HFB barriers',
        'gamma.theory_gdr': 'theoretical dipole resonances'},
}


@pytest.fixture
def mixed_tree(tmp_path, monkeypatch):
    for name in ('_ripl_version_override', '_ripl_path_override', 'RIPL_PATH'):
        monkeypatch.setattr(riplpy.config, name, getattr(riplpy.config, name))
    for release, tables in ONLY.items():
        for dataset, sample in tables.items():
            path = tmp_path / library._DATASETS[dataset].paths(release)[0].format(Z=92, A=206)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(SAMPLES[sample][1])
    return tmp_path


def _loaded():
    tables = {name for release in ONLY.values() for name in release}
    return {name for name in tables if getattr(getattr(riplpy, name.split('.')[0]).db, name.split('.')[1], None)}


@pytest.mark.filterwarnings('ignore')
@pytest.mark.parametrize('quick', [False, True])
@pytest.mark.parametrize('release', ['ripl4', 'ripl3'])
def test_chosen_release_loads_no_table_of_the_other(mixed_tree, release, quick):
    riplpy.load(mixed_tree, version=release, quick=quick)
    assert _loaded() == set(ONLY[release])


@pytest.mark.filterwarnings('ignore')
def test_both_releases_are_combined_only_without_a_choice(mixed_tree):
    riplpy.load(mixed_tree)
    assert _loaded() >= set(ONLY['ripl4']) | {'densities.bsfg', 'densities.hfb', 'masses.frdm1995'}


def test_lists_of_absent_tables_agree_with_the_library():
    """RiplLibrary knows the files of each release. load() must leave out the same tables."""
    for release, absent in riplpy.config.ABSENT_TABLES.items():
        names = {f'{section}.{name}' for section, tables in absent.items() for name in tables}
        other = 'ripl3' if release == 'ripl4' else 'ripl4'
        assert set(ONLY[other]) <= names
        for name in names & library._DATASETS.keys():
            assert not library._DATASETS[name].paths(release), name
