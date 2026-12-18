"""Damage that leaves a table readable is found by comparing checksums.

A row that is gone, or a file cut exactly after a row, looks like a shorter table.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import pytest

import riplpy
from riplpy import Nuclide, RiplLibrary, integrity, levels, masses
from riplpy import db as riplpy_db
from riplpy.exceptions import DamagedFileWarning, MissingDataWarning, RIPLPyError

ROWS = ''.join(f'  26  {A} Fe 2   -60.607     0.000\n' for A in range(45, 75))
DAMAGE = {
    'row missing': lambda t: t[:t.rstrip('\n').rfind('\n', 0, len(t) // 2) + 1] + t[t.index('\n', len(t) // 2) + 1:],
    'cut after a row': lambda t: t[:t.rindex('\n', 0, len(t) * 3 // 4) + 1],
    'one digit changed': lambda t: t[:len(t) // 2] + t[len(t) // 2:].replace('1', '7', 1),
}


def _load(path, reader=masses.ame20.Database):
    db = reader()
    db.load(str(path))
    return db


def _saved(tmp_path):
    source = tmp_path / 'source.dat'
    source.write_text(ROWS)
    path = tmp_path / 'table.dat'
    _load(source).save(str(path))
    return path


@pytest.fixture
def published(ripl_path, tmp_path):
    """A copy of one published table in the folder it belongs to."""
    path = tmp_path / 'masses' / 'mass-ame20.dat'
    path.parent.mkdir()
    shutil.copyfile(Path(ripl_path) / 'masses' / 'mass-ame20.dat', path)
    return path


@pytest.mark.parametrize('damage', DAMAGE)
def test_damaged_published_table_gives_a_warning_and_is_not_overwritten(published, damage):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        _load(published)
    before = DAMAGE[damage](published.read_text())
    published.write_text(before)
    with pytest.warns(UserWarning, match='mass-ame20.dat differs from the published RIPL-4 file'):
        db = _load(published)
    for write in (db.save, db.to_csv, db.to_json):
        with pytest.raises(RIPLPyError, match='another name'):
            write(str(published))
    assert published.read_text() == before


def test_warning_gives_the_number_of_lines(published):
    text = published.read_text()
    published.write_text(DAMAGE['cut after a row'](text))
    with pytest.warns(UserWarning, match=fr"It has {published.read_text().count(chr(10))} lines, and the "
                                         fr"published file {text.count(chr(10))}"):
        _load(published)


@pytest.mark.parametrize('damage', DAMAGE)
def test_damaged_saved_table_gives_a_warning_and_is_not_overwritten(tmp_path, damage):
    path = _saved(tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        db = _load(path)
    before = DAMAGE[damage](path.read_text())
    path.write_text(before)
    with pytest.warns(UserWarning, match=r'table.dat has changed since its checksum was saved'):
        _load(path)
    with pytest.raises(RIPLPyError, match='another name'):
        db.save(str(path))
    assert path.read_text() == before


def test_saved_table_has_a_standard_checksum_file(tmp_path):
    path = _saved(tmp_path)
    text = path.with_name('table.dat.sha256').read_text()
    assert text == f'{hashlib.sha256(path.read_bytes()).hexdigest()}  table.dat\n'


def test_edited_table_can_be_saved_again_and_again(published):
    """An edited RIPL table is no longer the published file, but it is what was saved."""
    for A in (200, 201):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            db = _load(published)
            db.remove(next(n for n in db.data if n.A == A))
            db.save(str(published))
    assert len(_load(published).data) == len(db.data)


def test_intended_change_is_accepted_without_its_checksum_file(tmp_path):
    path = _saved(tmp_path)
    path.write_text(path.read_text().replace('-60.607', '-60.608', 1))
    path.with_name('table.dat.sha256').unlink()
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        _load(path).save(str(path))


def test_restored_original_is_accepted_beside_an_old_checksum_file(published, ripl_path):
    db = _load(published)
    db.remove(next(iter(db.data)))
    db.save(str(published))
    shutil.copyfile(Path(ripl_path) / 'masses' / 'mass-ame20.dat', published)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        _load(published)


def test_windows_line_ends_are_not_damage(published):
    """Git for Windows can check out text files with CRLF."""
    published.write_bytes(published.read_bytes().replace(b'\n', b'\r\n'))
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        _load(published)


def test_folder_checksums_protect_files_that_riplpy_does_not_know(tmp_path):
    """The list that shasum -a 256 * > SHA256SUMS writes."""
    path = tmp_path / 'own.dat'
    path.write_text(ROWS)
    (tmp_path / 'SHA256SUMS').write_text(f'{hashlib.sha256(path.read_bytes()).hexdigest()} *./own.dat\n')
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        _load(path)
    path.write_text(DAMAGE['row missing'](ROWS))
    with pytest.warns(UserWarning, match='own.dat has changed'):
        _load(path)


def test_damaged_checksum_file_is_reported(tmp_path):
    path = _saved(tmp_path)
    path.with_name('table.dat.sha256').write_text('12ab')
    with pytest.warns(UserWarning, match=r'table\.dat\.sha256 holds no checksum'):
        _load(path)


def test_export_over_a_saved_table_keeps_its_checksum_right(tmp_path):
    path = _saved(tmp_path)
    _load(path).to_json(str(path))
    digest = path.with_name('table.dat.sha256').read_text().split()[0]
    assert digest == hashlib.sha256(path.read_bytes()).hexdigest()
    _load(tmp_path / 'source.dat').to_csv(str(tmp_path / 'new.csv'))
    assert not (tmp_path / 'new.csv.sha256').exists()


def test_disk_that_changes_the_data_is_noticed_before_the_old_file_is_replaced(tmp_path, monkeypatch):
    path = _saved(tmp_path)
    before, db = path.read_bytes(), _load(path)
    fsync = os.fsync

    def corrupt(descriptor):
        os.pwrite(descriptor, b'9', 200)
        fsync(descriptor)
    monkeypatch.setattr(os, 'fsync', corrupt)
    with pytest.raises(OSError, match='differs from what was written'):
        db.save(str(path))
    assert path.read_bytes() == before
    assert not [name for name in os.listdir(tmp_path) if name.endswith('.tmp')]


@pytest.mark.parametrize('step', range(1, 4))
def test_interrupted_save_leaves_a_table_that_agrees_with_its_checksum(tmp_path, monkeypatch, step):
    """The table and its checksum are two files. A stop between the two must not look like damage."""
    path = _saved(tmp_path)
    db = _load(path)
    db.remove(Nuclide(Z=26, A=50))
    replace, calls = os.replace, []

    class Killed(BaseException):
        pass

    def stop(*args):
        calls.append(args)
        if len(calls) == step:
            raise Killed
        replace(*args)
    monkeypatch.setattr(os, 'replace', stop)
    with pytest.raises(Killed):
        db.save(str(path))
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert len(_load(path).data) in (29, 30)


def test_every_page_of_the_library_reports_the_damage(published):
    library = RiplLibrary.open(published.parents[1], version='ripl4')
    assert 'warnings' not in library.query('masses.ame20', Z=26, A=56)
    published.write_text(DAMAGE['cut after a row'](published.read_text()))
    for _ in range(2):
        with pytest.warns(UserWarning, match='differs from the published'):
            page = library.query('masses.ame20', Z=26, A=56)
        assert 'masses/mass-ame20.dat differs from the published RIPL-4 file' in page['warnings'][0]
        assert str(published.parent) not in page['warnings'][0]


def test_missing_file_of_an_element_is_reported(ripl_path, tmp_path):
    folder = tmp_path / 'levels'
    folder.mkdir()
    for source in (Path(ripl_path) / 'levels').glob('z*.dat'):
        if source.name != 'z026.dat':
            (folder / source.name).symlink_to(source)
    with pytest.warns(DamagedFileWarning, match=r'1 file of RIPL is missing in .*levels: z026\.dat'):
        levels.discrete.load_all(str(tmp_path))


def test_damage_can_be_made_an_error(published):
    """A pipeline that must not go on with damaged data turns the warning into an error."""
    assert issubclass(DamagedFileWarning, MissingDataWarning)
    published.write_text(DAMAGE['cut after a row'](published.read_text()))
    with warnings.catch_warnings():
        warnings.simplefilter('error', DamagedFileWarning)
        with pytest.raises(DamagedFileWarning, match='differs from the published'):
            _load(published)


@pytest.mark.parametrize('report', [
    lambda: riplpy_db.warn_unreadable_rows('table.dat', 2),
    lambda: riplpy_db.warn_unreadable_file('table.dat', ValueError('bad')),
    lambda: riplpy_db.warn_cut_text('table.dat', ['no line end']),
])
def test_rows_left_out_are_reported_as_damage(report):
    with pytest.warns(DamagedFileWarning, match='table.dat'):
        report()


def test_missing_file_of_one_requested_element_is_reported(ripl_path, tmp_path):
    """Loading one element must not give an empty table without a word."""
    from riplpy.densities import qrpabe
    folder = tmp_path / 'densities' / 'total' / 'qrpabe'
    folder.mkdir(parents=True)
    for source in (Path(ripl_path) / 'densities' / 'total' / 'qrpabe').glob('z*.tab'):
        if source.name != 'z026.tab':
            (folder / source.name).symlink_to(source)
    with pytest.warns(DamagedFileWarning, match=r'z026\.tab .*RIPL publishes it'):
        assert not qrpabe.load(directory=str(tmp_path), Z=26).data
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert not qrpabe.load(directory=str(tmp_path), Z=150).data


def test_verify_lists_changed_missing_and_unknown_files(published, capsys):
    from riplpy.cli import main
    root = published.parents[1]
    published.write_text(DAMAGE['row missing'](published.read_text()))
    (root / 'masses' / 'own.dat').write_text('1\n')
    result = RiplLibrary.open(root, version='ripl4').verify()
    assert [item['file'] for item in result['changed']] == ['masses/mass-ame20.dat']
    assert 'masses/mass-ws4.dat' in result['missing']
    assert result['unknown'] == ['masses/own.dat']
    assert result['ok'] is False and result['intact'] == 0
    assert main(['--path', str(root), '--release', 'ripl4', 'verify']) == 1
    assert json.loads(capsys.readouterr().out) == result
    assert main(['verify', '--path', str(root), '--release', 'ripl4']) == 1
    assert json.loads(capsys.readouterr().out) == result
    with pytest.raises(SystemExit):
        main(['bundle', 'verify', '--help'])
    assert '--path' not in capsys.readouterr().out


def test_published_installation_is_intact(ripl_path):
    result = RiplLibrary.open(ripl_path).verify()
    assert result['ok'], (result['changed'][:3], result['missing'][:3])
    assert not result['changed'] and not result['missing'] and not result['older']
    assert result['intact'] > 100


def test_verify_checks_shared_paths_against_the_selected_release(tmp_path, monkeypatch):
    relative = 'masses/abundance.dat'
    path = tmp_path / relative
    path.parent.mkdir()
    editions = [
        (b'   1   1 H   99.985001  0.001000\n', 'ripl3', True),
        (b'Earlier RIPL-4 abundance\n', 'ripl4', False),
        (b'Current RIPL-4 abundance\n', 'ripl4', True),
    ]
    monkeypatch.setattr(integrity, '_published', lambda: {
        relative: [integrity._Published(hashlib.sha256(data).hexdigest(), len(data), 1, current, release)
                   for data, release, current in editions]
    })
    ripl4 = RiplLibrary.open(tmp_path, version='ripl4')
    ripl3 = RiplLibrary.open(tmp_path, version='ripl3')

    path.write_bytes(editions[0][0])
    assert ripl3.verify()['intact'] == 1
    assert 'warnings' not in ripl3.query('masses.natab')
    result = ripl4.verify()
    assert not result['ok'] and result['intact'] == 0
    assert [entry['file'] for entry in result['changed']] == [relative]
    assert 'published RIPL-4 file' in result['changed'][0]['message']
    with pytest.warns(DamagedFileWarning, match='published RIPL-4 file'):
        page = ripl4.query('masses.natab')
    assert page['warnings'] == page['manifest']['warnings'] == [result['changed'][0]['message']]

    path.write_bytes(editions[1][0])
    result = ripl4.verify()
    assert result['ok'] and result['older'] == [relative]

    path.write_bytes(editions[2][0])
    assert ripl4.verify()['intact'] == 1
    assert not ripl3.verify()['ok']


def test_a_query_checks_its_source_once_until_a_checksum_file_changes(tmp_path, monkeypatch):
    """Describing a changed file means reading it again, so the answer is kept between queries."""
    relative = 'masses/abundance.dat'
    path = tmp_path / relative
    path.parent.mkdir()
    published = b'   1   1 H   99.985001  0.001000\n'
    monkeypatch.setattr(integrity, '_published', lambda: {
        relative: [integrity._Published(hashlib.sha256(published).hexdigest(), len(published), 1, True, 'ripl4')],
    })
    path.write_bytes(b'   1   1 H   99.985002  0.001000\n')
    checks = []
    check = integrity.check
    monkeypatch.setattr(integrity, 'check', lambda *args, **kwargs: checks.append(args) or check(*args, **kwargs))
    library = RiplLibrary.open(tmp_path, version='ripl4')

    for _ in range(3):
        with pytest.warns(DamagedFileWarning, match='published RIPL-4 file'):
            assert len(library.query('masses.natab')['warnings']) == 1
    assert len(checks) == 1

    # Recording the edit in a checksum file ends the warning in the same process.
    checksum_file = Path(f'{path}.sha256')
    checksum_file.write_text(f'{hashlib.sha256(path.read_bytes()).hexdigest()}  abundance.dat\n')
    for _ in range(3):
        assert 'warnings' not in library.query('masses.natab')
    assert len(checks) == 2

    # Without the checksum file the warning is back, from the check made at the start.
    checksum_file.unlink()
    with pytest.warns(DamagedFileWarning, match='published RIPL-4 file'):
        library.query('masses.natab')
    assert len(checks) == 2


def test_no_reader_opens_a_file_without_the_check():
    """All readers go through db.open_input, or a damaged file could pass."""
    package = Path(riplpy.__file__).parent
    allowed = {'config.py', 'db.py', 'integrity.py', '_faithful.py', 'analysis.py', 'library.py', 'cli.py', '_layout.py', 'test.py'}
    for path in package.rglob('*.py'):
        if path.name not in allowed:
            code = path.read_text(encoding='utf-8')
            assert ' open(' not in code and '(open(' not in code, path
            assert '.read_text(' not in code and '.read_bytes(' not in code, path


def test_checksum_list_matches_the_readers():
    """Every dataset of the current RIPL-4 release has its files in the list."""
    known = integrity.published_files('ripl4')
    for name, spec in riplpy.library._DATASETS.items():
        paths = [p.format(Z=26, A=56) for p in spec.paths('ripl4')]
        if spec.archive4:
            paths = [spec.archive4]
        if paths and name != 'gamma.tlo':  # not part of the RIPL-4 repository
            assert any(path in known for path in paths), name
