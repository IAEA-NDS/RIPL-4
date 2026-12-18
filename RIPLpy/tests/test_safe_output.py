"""A save or export that fails leaves the existing file exactly as it was."""
import errno
import os
import stat
import subprocess
import sys
import warnings

import pytest

import riplpy
from riplpy import Nuclide, masses
from riplpy.db import open_output
from riplpy.exceptions import RIPLPyError
from tests.checksums import accept

ROW = '  26  {0} Fe 2   -60.607     0.000\n'
WRITERS = {'save': lambda db, path: db.save(path), 'to_csv': lambda db, path: db.to_csv(path),
           'to_json': lambda db, path: db.to_json(path)}


@pytest.fixture
def table(tmp_path):
    path = tmp_path / 'mass-ame20.dat'
    path.write_text(''.join(ROW.format(A) for A in range(45, 75)))
    db = masses.ame20.Database()
    db.load(str(path))
    return path, db


class Unwritable:
    @property
    def as_dict(self):
        raise ValueError('This value cannot be written')


def _fail(*args):
    raise OSError(errno.ENOSPC, 'No space left on device')


@pytest.mark.parametrize('writer', WRITERS)
@pytest.mark.parametrize('call', ['fsync', 'replace'])
def test_failed_write_keeps_the_existing_file(table, monkeypatch, writer, call):
    path, db = table
    before = path.read_bytes()
    monkeypatch.setattr(os, call, _fail)
    with pytest.raises(OSError, match='No space left'):
        WRITERS[writer](db, str(path))
    assert path.read_bytes() == before
    assert os.listdir(path.parent) == [path.name]


@pytest.mark.parametrize('writer', WRITERS)
def test_entry_that_cannot_be_written_keeps_the_existing_file(table, writer):
    path, db = table
    before = path.read_bytes()
    db.data[Nuclide(Z=26, A=74)].Mexp = Unwritable()
    with pytest.raises((TypeError, ValueError)):
        WRITERS[writer](db, str(path))
    assert path.read_bytes() == before
    assert os.listdir(path.parent) == [path.name]


@pytest.mark.skipif(sys.platform == 'win32', reason='Windows has no file-size limit')
@pytest.mark.parametrize('writer', WRITERS)
def test_disk_that_fills_up_keeps_the_existing_file(table, writer):
    """The operating system stops the write after 512 bytes, as a full disk or quota does."""
    path, _ = table
    before = path.read_bytes()
    code = f"""
import resource, signal
from riplpy.masses import ame20
db = ame20.Database()
db.load({str(path)!r})
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (512, 512))
try:
    db.{writer}({str(path)!r})
except OSError:
    print('failed')
"""
    run = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                         env={**os.environ, 'PYTHONPATH': os.pathsep.join(sys.path)})
    assert run.stdout.strip() == 'failed', run.stderr
    assert path.read_bytes() == before
    assert os.listdir(path.parent) == [path.name]


def test_interrupted_write_keeps_the_existing_file(tmp_path):
    path = tmp_path / 'table.dat'
    path.write_text('original\n')
    with pytest.raises(KeyboardInterrupt):
        with open_output(path) as fp:
            fp.write('new')
            raise KeyboardInterrupt
    assert path.read_text() == 'original\n'
    assert os.listdir(tmp_path) == ['table.dat']


def test_output_replaces_the_file_with_its_permissions_and_links(tmp_path):
    path, link = tmp_path / 'table.dat', tmp_path / 'link.dat'
    path.write_text('original\n')
    path.chmod(0o640)
    try:
        link.symlink_to(path)
    except OSError:
        pytest.skip('Symbolic links are not available')
    with open_output(link) as fp:
        fp.write('new\n')
        assert path.read_text() == 'original\n'
    assert link.is_symlink() and path.read_text() == 'new\n'
    if sys.platform != 'win32':
        assert stat.S_IMODE(path.stat().st_mode) == 0o640


def test_new_file_has_the_usual_permissions(tmp_path):
    with open_output(tmp_path / 'new.dat') as fp:
        fp.write('new\n')
    (tmp_path / 'plain.dat').write_text('new\n')
    assert (tmp_path / 'new.dat').stat().st_mode == (tmp_path / 'plain.dat').stat().st_mode


def test_write_protected_file_is_not_replaced(tmp_path):
    path = tmp_path / 'table.dat'
    path.write_text('original\n')
    path.chmod(0o444)
    if os.access(path, os.W_OK):
        pytest.skip('This user may write to every file')
    with pytest.raises(PermissionError, match='table.dat'):
        with open_output(path) as fp:
            fp.write('new\n')
    assert path.read_text() == 'original\n'


def test_folder_that_does_not_exist_is_named(table, tmp_path):
    _, db = table
    with pytest.raises(FileNotFoundError, match=r"absent.saved\.dat'$"):
        db.save(str(tmp_path / 'absent' / 'saved.dat'))


def test_failed_configuration_write_keeps_the_old_path(tmp_path, monkeypatch):
    config = tmp_path / '.riplpyrc'
    config.write_text('RIPL_PATH = /old\n')
    monkeypatch.setattr(riplpy.config, '_CONFIG_FILE', str(config))
    monkeypatch.setattr(os, 'fsync', _fail)
    with pytest.raises(OSError, match='No space left'):
        riplpy.config.write_config_file(str(tmp_path))
    assert config.read_text() == 'RIPL_PATH = /old\n'


@pytest.mark.parametrize('module, folder, name, text', [
    ('gsf', 'gamma-strength-micro', 'z026.dat',
     ' Z=  26 A=  56 Fe\n  U[MeV]  fE1[mb/MeV]\n    0.100   1.000E-05\n'),
    ('smlo_m1', 'smlo_M1', 'z026_m1', ' Z=  26 A=  56\n  U[MeV]  T=0\n    0.100   1.000E-05\n'),
    ('smlo_e1', 'smlo_E1', 'fe1_the_026_056_photoabs_h_SMLO.dat',
     '# Z = 26, A = 56\n#   E         T=0.0\n    0.100   0.145E-11\n')])
def test_other_files_in_a_folder_of_tables_are_not_read(tmp_path, module, folder, name, text):
    """macOS adds .DS_Store, and a save that was killed leaves a .tmp file."""
    tables = tmp_path / 'gamma' / folder
    tables.mkdir(parents=True)
    (tables / name).write_text(text)
    (tables / '.DS_Store').write_bytes(b'\0\1Bud1')
    (tables / f'{name}.0123456789abcdef.tmp').write_text(text.replace('56', '57').replace('1.000', '1.0x'))
    accept(tmp_path)
    db = getattr(riplpy.gamma, module).Database()
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        db.load_all(str(tmp_path))
    assert list(db.data) == [Nuclide(Z=26, A=56)]


@pytest.mark.parametrize('writer', WRITERS)
@pytest.mark.parametrize('damage', [lambda t: t.replace('-60.607', '-60.6x7', 1), lambda t: t[:-9]],
                         ids=['unreadable value', 'cut-off file'])
def test_rows_that_were_left_out_are_not_deleted_by_a_save(table, writer, damage):
    """The rows are only in the file, so writing the table over it would lose them."""
    path, _ = table
    path.write_text(damage(path.read_text()))
    before = path.read_bytes()
    db = masses.ame20.Database()
    with pytest.warns(UserWarning):
        db.load(str(path))
    link = path.with_name('link.dat')
    link.symlink_to(path)
    for target in (path, link):
        with pytest.raises(RIPLPyError, match='could not be read.*another name'):
            WRITERS[writer](db, str(target))
        assert path.read_bytes() == before
    WRITERS[writer](db, str(path.with_name('other.dat')))
    assert path.with_name('other.dat').stat().st_size


def test_repaired_file_can_be_saved_again(table):
    path, good = table
    text = path.read_text()
    path.write_text(text.replace('-60.607', '-60.6x7', 1))
    db = masses.ame20.Database()
    with pytest.warns(UserWarning):
        db.load(str(path))
    path.write_text(text)
    db.load(str(path))
    db.save(str(path))
    assert path.read_text().count(' Fe 2 ') == len(good.data) == 30
