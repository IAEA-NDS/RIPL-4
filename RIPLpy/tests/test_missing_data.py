# -*- coding: utf-8 -*-
"""Tests that databases left empty by missing data files are reported.

A database whose data file is absent from the RIPL tree is loaded as empty
(or None) so that the rest of RIPL still loads. These tests check that
riplpy.load() says so with a warning shown by default, and that
riplpy.missing_databases() lists them, without listing the heavy tables
that load() skips on purpose.
"""

import warnings

import pytest

import riplpy
from riplpy.db import _DbAccessor
from riplpy.exceptions import MissingDataWarning, NucleusNotFoundError


@pytest.mark.parametrize('quick', [False, True])
def test_partial_reload_drops_stale_mass_tables_and_loads_later_models(
        monkeypatch, tmp_path, quick):
    monkeypatch.setattr(riplpy, 'sections', ('masses',))
    monkeypatch.setattr(riplpy.config, '_ripl_version_override', None)
    monkeypatch.setattr(riplpy.masses, 'db', _DbAccessor())
    first = tmp_path / 'first' / 'masses'
    second = tmp_path / 'second' / 'masses'
    for path in (first, second):
        path.mkdir(parents=True)
    frdm = '  26  56 Fe 2   -60.607     0.000   -60.530     0.130   0.117   0.000   0.030  -0.007\n'
    (first / 'mass-ame20.dat').write_text('  26  56 Fe 2   -60.607     0.000\n')
    (first / 'mass-frdm12.dat').write_text(frdm)
    (second / 'mass-frdm12.dat').write_text(frdm.replace('-60.530', '-60.531'))

    with pytest.warns(MissingDataWarning):
        riplpy.load(first.parent, quick=quick, version='ripl4')
    assert riplpy.get_mass('Fe56') == -60.607
    assert riplpy.get_mass(26, 56, 'frdm12') == -60.530
    with pytest.warns(MissingDataWarning, match=r'masses\.ame20'):
        riplpy.load(second.parent, quick=quick, version='ripl4')
    assert 'masses.ame20' in riplpy.missing_databases(second.parent)
    assert 'masses.frdm2012' not in riplpy.missing_databases(second.parent)
    with pytest.raises(NucleusNotFoundError):
        riplpy.get_mass('Fe56')
    assert riplpy.get_mass('Fe56', model='frdm12') == -60.531


@pytest.fixture
def trees(monkeypatch, tmp_path):
    """One tree with RIPL-4 files only and one without any marker file."""
    for name in ('_ripl_version_override', '_ripl_path_override', 'RIPL_PATH'):
        monkeypatch.setattr(riplpy.config, name, getattr(riplpy.config, name))
    current, unmarked = tmp_path / 'ripl4', tmp_path / 'unmarked'
    (current / 'masses').mkdir(parents=True)
    (current / 'masses' / 'mass-ame20.dat').write_text('  26  56 Fe 2   -60.607     0.000\n')
    unmarked.mkdir()
    return current, unmarked


@pytest.mark.parametrize('directory', ['absent', None])
def test_failed_load_keeps_the_selected_release(trees, monkeypatch, tmp_path, directory):
    _, unmarked = trees
    riplpy.set_path(unmarked, version='ripl4')
    if directory is None:
        def fail(*args):
            raise OSError('disk error')
        monkeypatch.setattr(riplpy, '_parallel_load', fail)
    with pytest.raises(OSError):
        riplpy.load(directory and tmp_path / directory, version='ripl3')
    assert riplpy.get_version() == 'ripl4'


def test_release_that_contradicts_the_files_is_refused(trees):
    """Forcing ripl3 on RIPL-4 files gave empty tables and wrong provenance."""
    from riplpy import QueryError, RiplLibrary
    current, unmarked = trees
    for select in (riplpy.set_path, riplpy.load):
        with pytest.raises(ValueError, match='RIPL-4'):
            select(current, version='ripl3')
    with pytest.raises(QueryError, match='RIPL-4') as failure:
        RiplLibrary.open(current, version='ripl3')
    assert failure.value.code == 'release_mismatch'
    # A selection made for one tree does not apply to another that contradicts it.
    riplpy.set_path(unmarked, version='ripl3')
    assert riplpy.get_version() == 'ripl3'
    assert riplpy.get_version(current) == 'ripl4'


@pytest.mark.parametrize('section', riplpy.sections)
def test_loading_one_section_from_a_folder_without_its_files_warns(section, tmp_path):
    """A wrong folder must not look like a successful load of nothing."""
    with pytest.warns(MissingDataWarning, match=rf'riplpy\.{section}\.load\(\).*{section}\.') as caught:
        getattr(riplpy, section).load(str(tmp_path))
    assert caught[0].filename == __file__


def test_lookup_in_a_table_without_data_says_so(ripl_path):
    """RIPL-4 has no FRDM1995 table, which is not the same as no Pb-208 in it."""
    riplpy.masses.load(directory=ripl_path)
    with pytest.raises(NucleusNotFoundError, match=r'masses\.frdm95 \(empty\).* has no data'):
        riplpy.get_mass(82, 208, model='frdm95')
    with pytest.raises(NucleusNotFoundError) as failure:
        riplpy.get_mass(82, 100)
    assert 'no data' not in str(failure.value)


@pytest.fixture(scope="module")
def missing(ripl_path):
    """Load RIPL once, capturing the warning, and return (warning, list)."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        riplpy.load(directory=ripl_path)
    record = [w for w in caught if issubclass(w.category, MissingDataWarning)]
    return record, riplpy.missing_databases()


def test_load_warns_with_missing_names(missing):
    """The warning text names every database that missing_databases() lists."""
    record, names = missing
    if not names:
        assert record == []
        pytest.skip("This RIPL tree has every data file; nothing to report")
    assert len(record) == 1
    message = str(record[-1].message)
    for name in names:
        assert name in message


def test_missing_databases_are_empty(missing):
    """Every listed database is really None or empty."""
    _, names = missing
    for name in names:
        section, db_name = name.split('.')
        value = getattr(getattr(riplpy, section).db, db_name)
        assert value is None or len(value) == 0


def test_skipped_heavy_tables_not_listed(missing):
    """Tables that load() skips by default are not reported as missing."""
    _, names = missing
    for name in ('gamma.gsf', 'gamma.tlo', 'gamma.psf',
                 'fission.hfbpath_bskg3', 'fission.nld_fis',
                 'masses.density_bskg3'):
        assert name not in names


def test_loaded_databases_not_listed(missing):
    """Databases that loaded entries are not reported."""
    _, names = missing
    assert len(riplpy.masses.db.ame20) > 0
    assert 'masses.ame20' not in names


def test_a_mistyped_environment_path_is_reported(trees, monkeypatch, tmp_path):
    """Data from an auto-detected folder must not stand in for the requested one unnoticed."""
    current, _ = trees
    monkeypatch.setattr(riplpy.config, '_ripl_path_override', None)
    monkeypatch.setattr(riplpy.config, '_read_config_file', lambda: str(current))
    monkeypatch.setenv('RIPL_LOCATION', str(tmp_path / 'mistyped'))
    with pytest.warns(UserWarning, match='RIPL_LOCATION.*mistyped.*ripl4'):
        assert riplpy.get_path() == str(current)


@pytest.mark.parametrize('quick', [False, True])
@pytest.mark.parametrize('version, section, name, module, message', [
    ('ripl4', 'masses', 'mass-frdm12.dat', 'frdm12', r'masses is not .*mass-frdm12\.dat'),
    ('ripl3', 'gamma', 'gdr-parameters-theor.dat', 'gdr', r'gamma\.theory_gdr is not completely loaded')])
def test_load_names_a_table_that_cannot_be_read(
        monkeypatch, tmp_path, quick, version, section, name, module, message):
    """Its table is absent, and for masses the ones after it, so say which file it is."""
    def refuse(path):
        raise PermissionError(f'Permission denied: {path}')

    monkeypatch.setattr(riplpy, 'sections', (section,))
    monkeypatch.setattr(riplpy.config, '_ripl_version_override', None)
    monkeypatch.setattr(getattr(riplpy, section), 'db', _DbAccessor())
    monkeypatch.setattr(getattr(getattr(riplpy, section), module).Database, 'reader', staticmethod(refuse))
    (tmp_path / section).mkdir()
    (tmp_path / section / name).write_text('')
    with pytest.warns(MissingDataWarning, match=message):
        riplpy.load(tmp_path, quick=quick, version=version)


def test_load_says_when_a_folder_holds_both_releases(trees, recwarn):
    """Without a choice, files of both releases are combined. The user must know that."""
    current, _ = trees
    (current / 'masses' / 'mass-hfb14.dat').write_text('  26  56 Fe 2   -60.607     0.000\n')
    with pytest.warns(UserWarning, match=r"holds files of RIPL-3 and RIPL-4.*version='ripl4'"):
        riplpy.load(current)
    recwarn.clear()
    riplpy.load(current, version='ripl4')
    assert not any('holds files of' in str(warning.message) for warning in recwarn)
