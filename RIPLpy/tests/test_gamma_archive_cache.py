# -*- coding: utf-8 -*-
"""The cache of unpacked gamma archives must never mix two RIPL installations.

RIPL-4 ships the per-nucleus gamma tables as zip archives. The section loaders
unpack them once into a cache directory. The cache is shared by every RIPL
installation on the machine, so an entry has to be tied to the exact content of
the archive it came from.
"""

import os
import zipfile

import pytest

from riplpy.collections import Nuclide
from riplpy.gamma import _layout, d1m


@pytest.fixture(autouse=True)
def private_cache(tmp_path, monkeypatch):
    monkeypatch.setenv('RIPLPY_CACHE', str(tmp_path / 'cache'))


def _table(value):
    return f' Z=  26 A=  56\n    E[MeV]   U=000MeV\n     1.000   {value}\n'


def _install(root, tables):
    """Write gamma/d1m.zip with stored members and a fixed modification time."""
    archive = root / 'gamma' / 'd1m.zip'
    archive.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive, 'w') as bundle:
        for name, text in tables.items():
            bundle.writestr(zipfile.ZipInfo(f'd1m/{name}', (2024, 1, 1, 0, 0, 0)), text)
    os.utime(archive, (1_700_000_000, 1_700_000_000))
    return root


def _first_iron_value(root):
    return d1m.load_all(directory=str(root)).data[Nuclide(Z=26, A=56)]['fE1'][0]


def _tables(root):
    return sorted(set(os.listdir(_layout.resolve_data_dir(str(root), 'gamma/d1m'))) - {'SHA256SUMS'})


def test_damage_to_an_unpacked_table_is_reported(tmp_path):
    root = _install(tmp_path / 'ripl', {'z026_e1': _table('2.0E-08')})
    with pytest.warns(UserWarning, match='d1m.zip differs from the published RIPL-4 file. It has .* bytes'):
        folder = _layout.resolve_data_dir(str(root), 'gamma/d1m')
    unpacked = os.path.join(folder, 'z026_e1')
    d1m.load(file_path=unpacked)
    with open(unpacked, 'a') as fp:
        fp.write('     2.000   3.0E-08\n')
    with pytest.warns(UserWarning, match='z026_e1 has changed since its checksum was saved in SHA256SUMS'):
        d1m.load(file_path=unpacked)


def test_installations_with_equal_size_and_time_do_not_share_entries(tmp_path):
    one = _install(tmp_path / 'one', {'z026_e1': _table('2.0E-08')})
    two = _install(tmp_path / 'two', {'z026_e1': _table('7.0E-08')})
    first, second = (os.stat(root / 'gamma/d1m.zip') for root in (one, two))
    assert (first.st_size, first.st_mtime) == (second.st_size, second.st_mtime)

    assert _first_iron_value(one) == 2.0e-8
    assert _first_iron_value(two) == 7.0e-8
    assert _first_iron_value(one) == 2.0e-8


def test_tables_removed_from_an_archive_are_not_served(tmp_path):
    root = _install(tmp_path / 'ripl', {'z026_e1': _table('2.0E-08'), 'z028_e1': _table('3.0E-08')})
    assert _tables(root) == ['z026_e1', 'z028_e1']

    _install(root, {'z026_e1': _table('2.0E-08')})
    assert _tables(root) == ['z026_e1']


def test_interrupted_unpacking_leaves_nothing_to_reuse(tmp_path, monkeypatch):
    root = _install(tmp_path / 'ripl', {'z026_e1': _table('2.0E-08'), 'z028_e1': _table('3.0E-08')})
    extract = zipfile.ZipFile.extractall

    def stop_part_way(self, path, members):
        extract(self, path, members=members[:1])
        raise OSError('disk full')

    monkeypatch.setattr(zipfile.ZipFile, 'extractall', stop_part_way)
    assert _layout.resolve_data_dir(str(root), 'gamma/d1m') is None
    assert not [name for _, _, names in os.walk(_layout.cache_root()) for name in names]

    monkeypatch.setattr(zipfile.ZipFile, 'extractall', extract)
    assert len(_tables(root)) == 2


def test_an_unchanged_archive_is_unpacked_once(tmp_path, monkeypatch):
    root = _install(tmp_path / 'ripl', {'z026_e1': _table('2.0E-08')})
    first = _layout.resolve_data_dir(str(root), 'gamma/d1m')

    def unexpected(*args, **kwargs):
        raise AssertionError('the archive was unpacked again')

    monkeypatch.setattr(zipfile.ZipFile, 'extractall', unexpected)
    assert _layout.resolve_data_dir(str(root), 'gamma/d1m') == first
