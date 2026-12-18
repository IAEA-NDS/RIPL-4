"""A table that is loaded and saved again must come back as it was.

Saving an unchanged table gives the same bytes as the file it was read from.
After an edit, only the rows of the changed entries differ: the comments,
column titles, spacing, number notation and line ends of all other rows stay
as they were. The values always read back as they were saved.

RIPL-3 files are checked when RIPL3_LOCATION names a RIPL-3 tree.
"""
import os
import warnings
from pathlib import Path

import pytest

from riplpy import library
from riplpy.masses import ame20, density_d1m

from .conftest import RIPL_PATH

ROOTS = {'ripl4': RIPL_PATH, 'ripl3': os.environ.get('RIPL3_LOCATION')}


def _first_file(root, pattern):
    for Z in (26, 8, 92, 1):
        path = Path(root) / pattern.format(Z=Z, A=2 * Z + 4)
        if path.is_file():
            return path
    return None


def _writable():
    """One file of each writable table that is present, so that absent ones add no skipped tests."""
    tables = [(f'{release}-{name}', spec.parser, release, pattern)
              for name, spec in library._DATASETS.items()
              if isinstance(spec.parser, type) and spec.parser().capabilities()['writable']
              for release in ('ripl4', 'ripl3') for pattern in spec.paths(release)]
    tables.append(('ripl4-masses.density_d1m', density_d1m.Database, 'ripl4', 'masses/Density-d1m/z{Z:03d}.dat'))
    seen = set()
    for label, cls, release, pattern in tables:
        path = _first_file(ROOTS[release], pattern) if ROOTS[release] else None
        if path is not None and path not in seen:
            seen.add(path)
            yield pytest.param(cls, path, id=f'{label}-{path.name}')


def _load(cls, path):
    db = cls()
    db.load(str(path))
    return db


@pytest.mark.parametrize('cls, path', _writable())
def test_unchanged_table_is_saved_as_it_was_read(tmp_path, cls, path):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        db = _load(cls, path)
        db.save(str(tmp_path / path.name))
    saved = (tmp_path / path.name).read_bytes()
    original = path.read_bytes()
    if saved != original:
        lines = [(a, b) for a, b in zip(original.splitlines(True), saved.splitlines(True)) if a != b]
        counts = (len(original.splitlines()), len(saved.splitlines()))
        pytest.fail(f'{len(lines)} lines differ, first: {lines[:1]}; line counts {counts}')


@pytest.fixture
def masses(ripl_path):
    return Path(ripl_path) / 'masses' / 'mass-ame20.dat'


def _differing_lines(a: Path, b: Path) -> list:
    import difflib
    return [line for line in difflib.diff_bytes(difflib.unified_diff, a.read_bytes().splitlines(True),
                                                b.read_bytes().splitlines(True), n=0)
            if line[:1] in (b'+', b'-') and not line.startswith((b'+++', b'---'))]


def test_edited_entry_changes_only_its_own_row(masses, tmp_path):
    db = _load(ame20.Database, masses)
    fe56 = next(n for n in db.data if n.Z == 26 and n.A == 56)
    db.data[fe56].Mexp = -60.000
    out = tmp_path / 'mass-ame20.dat'
    db.save(str(out))
    changed = _differing_lines(masses, out)
    assert len(changed) == 2, changed
    assert b'-60.000' in changed[1] and b' 26  56 ' in changed[1]
    assert _load(ame20.Database, out).data[fe56].Mexp == -60.000


def test_removed_entry_takes_only_its_own_row(masses, tmp_path):
    db = _load(ame20.Database, masses)
    db.remove(next(n for n in db.data if n.Z == 26 and n.A == 56))
    out = tmp_path / 'mass-ame20.dat'
    db.save(str(out))
    changed = _differing_lines(masses, out)
    assert len(changed) == 1 and changed[0].startswith(b'-') and b' 26  56 ' in changed[0], changed


def test_saved_table_reads_back_with_the_same_values_after_many_loops(masses, tmp_path):
    db = _load(ame20.Database, masses)
    fe56 = next(n for n in db.data if n.Z == 26 and n.A == 56)
    db.data[fe56].Mexp = -60.000
    path = tmp_path / 'mass-ame20.dat'
    db.save(str(path))
    first = path.read_bytes()
    for _ in range(3):
        again = _load(ame20.Database, path)
        assert {n: e.Mexp for n, e in again.data.items()} == {n: e.Mexp for n, e in db.data.items()}
        again.save(str(path))
        assert path.read_bytes() == first


@pytest.mark.parametrize('cls, path', _writable())
def test_entry_deleted_from_the_data_is_gone_after_a_save(tmp_path, cls, path):
    """The rows of the other entries stay as they were, and none comes back."""
    import difflib
    db = _load(cls, path)
    keys = list(db.data)
    key = keys[len(keys) // 2]
    del db.data[key]
    db.save(str(tmp_path / path.name))
    back = _load(cls, tmp_path / path.name)
    assert key not in back.data
    assert list(back.data) == keys[:len(keys) // 2] + keys[len(keys) // 2 + 1:]
    changes = list(difflib.diff_bytes(difflib.unified_diff, path.read_bytes().splitlines(True),
                                      (tmp_path / path.name).read_bytes().splitlines(True), n=0))
    assert not [line for line in changes if line.startswith(b'+') and not line.startswith(b'+++')]


def test_entry_put_back_keeps_its_own_row(masses, tmp_path):
    """The row may move, since new entries come last, but it is not rewritten."""
    db = _load(ame20.Database, masses)
    fe56 = next(n for n in db.data if n.Z == 12 and n.A == 19)  # 'MG' in the file, 'Mg' in RIPLpy's layout
    entry = db.data[fe56]
    del db.data[fe56]
    db.data[fe56] = entry
    out = tmp_path / 'mass-ame20.dat'
    db.save(str(out))
    assert sorted(out.read_bytes().splitlines(True)) == sorted(masses.read_bytes().splitlines(True))
