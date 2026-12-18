# -*- coding: utf-8 -*-
"""Save a table with the layout of the file that it was read from.

RIPLpy writes each table in one layout of its own. The RIPL files are not all in
that layout: their comments, column titles, spacing, number notation (``.007``
or ``0.007``), symbols (``MG`` or ``Mg``) and line ends differ from file to file,
and sometimes from row to row. A table that is read and saved unchanged must not
change, and an edited table must change only in the rows that were edited.

A database therefore remembers the file that ``load()`` read. ``save(path)``

1. writes the table in RIPLpy's layout, as before,
2. reads that file again and writes it in RIPLpy's layout as well,
3. matches the lines of step 2 with those of the file, by their numbers and words,
4. and takes the changes from step 2 to step 1 over into the file. Lines that
   did not change are written as they were, byte for byte.

The result is read back. Only if it gives the same table as step 1 does it take
the place of RIPLpy's layout. Otherwise the table is saved in RIPLpy's layout.
"""
from collections import defaultdict as _defaultdict
from contextvars import ContextVar as _ContextVar
import difflib as _difflib
import functools as _functools
import os as _os
import tempfile as _tempfile
import warnings as _warnings

_loading = _ContextVar('loading', default=False)
_saving = _ContextVar('saving', default=False)
SOURCES = '_riplpy_sources'


def remember_source(load):
    """Wrap ``load(fpath, ...)`` so that the database remembers which files it read."""
    @_functools.wraps(load)
    def wrapper(self, *args, **kwargs):
        if _loading.get():
            return load(self, *args, **kwargs)
        token = _loading.set(True)
        try:
            result = load(self, *args, **kwargs)
        finally:
            _loading.reset(token)
        fpath = args[0] if args else kwargs.get('fpath')
        try:
            path = _os.path.realpath(fpath) if _os.path.isfile(fpath) else None
        except TypeError:
            path = None
        rest = {k: v for k, v in kwargs.items() if k != 'fpath'}
        self.__dict__.setdefault(SOURCES, []).append((path, args[1:], rest))
        return result
    wrapper._remembers_source = True
    return wrapper


def keep_layout(save):
    """Wrap ``save(fpath)`` so that it keeps the layout of the file that was read."""
    @_functools.wraps(save)
    def wrapper(self, fpath, *args, **kwargs):
        if _saving.get():
            return save(self, fpath, *args, **kwargs)
        token = _saving.set(True)
        try:
            content = None if args or kwargs else _in_original_layout(self, save, fpath)
            if content is None:
                return save(self, fpath, *args, **kwargs)
            from riplpy.db import open_output
            with open_output(fpath, newline='') as fp:
                fp.flush()
                fp.buffer.write(content)
        finally:
            _saving.reset(token)
    wrapper._keeps_layout = True
    return wrapper


def _source(db):
    sources = db.__dict__.get(SOURCES) or []
    if len(sources) != 1 or sources[0][0] is None or not _os.path.isfile(sources[0][0]):
        return None
    return sources[0]


def _in_riplpy_layout(db, save, folder, name) -> bytes:
    from riplpy import db as _db
    path = _os.path.join(folder, name)
    # The text is kept in memory, unless the writer does not write it through open_output.
    with _db._written_to_memory(path) as kept:
        save(db, path)
    content = kept[_os.path.realpath(path)]
    if content is not None:
        return content
    with open(path, 'rb') as fp:
        content = fp.read()
    _os.unlink(path)
    with _suppress_missing():
        _os.unlink(path + '.sha256')
    return content


class _suppress_missing:
    def __enter__(self):
        return self

    def __exit__(self, kind, value, traceback):
        return kind is not None and issubclass(kind, FileNotFoundError)


def _read_quietly(cls, path, args, kwargs):
    from riplpy import integrity
    db = cls()
    with _warnings.catch_warnings(), integrity.checked_by_caller():
        _warnings.simplefilter('ignore')
        db.load(path, *args, **kwargs)
    return db


def _in_original_layout(db, save, fpath) -> bytes | None:
    """Return the table in the layout of its source file, or None if that cannot be done."""
    source = _source(db)
    if source is None:
        return None
    path, args, kwargs = source
    name = _os.path.basename(path)
    try:
        with _tempfile.TemporaryDirectory() as folder:
            # The file is read once, so that the copy and the bytes below agree.
            with open(path, 'rb') as fp:
                original = fp.read()
            copy = _os.path.join(folder, 'source', name)
            _os.mkdir(_os.path.dirname(copy))
            with open(copy, 'wb') as fp:
                fp.write(original)
            current = _in_riplpy_layout(db, save, folder, name)
            base = _in_riplpy_layout(_read_quietly(type(db), copy, args, kwargs), save, folder, name)
            if base == current:
                return original  # Nothing was changed.
            merged = merge(original, base, current)
            if merged is None:
                return None
            with open(copy, 'wb') as fp:
                fp.write(merged)
            if _in_riplpy_layout(_read_quietly(type(db), copy, args, kwargs), save, folder, name) != current:
                return None
            return merged
    except Exception:  # noqa: BLE001 - RIPLpy's own layout is always a valid answer.
        return None


@_functools.lru_cache(maxsize=65536)
def _key(line: str) -> tuple:
    """Return what a line says, without its layout: its numbers and its words."""
    try:
        numbers = tuple(map(float, line.split()))  # A line of plain numbers, the common case, is quick.
    except ValueError:
        pass
    else:
        if sum(numbers) == sum(numbers):  # No number is NaN, and no infinities cancel.
            return numbers
    key = []
    for token in line.split():
        if not token.strip('-'):
            continue  # A dash that stands for a missing value
        try:
            value = float(token.replace('D', 'E').replace('d', 'e'))
        except ValueError:
            key.append(token.upper())
        else:
            key.append('nan' if value != value else value)
    return tuple(key)


def _opcodes(a: list, b: list) -> list:
    """Return difflib's opcodes, matching the identical start and end first, which is fast."""
    start = 0
    while start < min(len(a), len(b)) and a[start] == b[start]:
        start += 1
    end = 0
    while end < min(len(a), len(b)) - start and a[-1 - end] == b[-1 - end]:
        end += 1
    middle = _difflib.SequenceMatcher(None, a[start:len(a) - end], b[start:len(b) - end], autojunk=False)
    result = [('equal', 0, start, 0, start)] if start else []
    result += [(tag, i1 + start, i2 + start, j1 + start, j2 + start) for tag, i1, i2, j1, j2 in middle.get_opcodes()
               if i1 != i2 or j1 != j2]
    if end:
        result.append(('equal', len(a) - end, len(a), len(b) - end, len(b)))
    return result


def _align(texts: list, base_lines: list) -> dict | None:
    """Return which line of the file shows each line of the table in RIPLpy's layout.

    Return None if too few lines can be matched: the file is then not in the
    format of this table.
    """
    if len(texts) == len(base_lines):
        # Most RIPL files have a line for each line RIPLpy writes. Lines in the
        # same place that say the same in other words, such as a title with
        # more details, are then taken to be the same line, without a search.
        differ = sum(1 for a, b in zip(texts, base_lines) if a != b and _key(a) != _key(b))
        if differ * 5 <= len(texts):
            return {j: j for j in range(len(texts))}
    keys = [_key(line) for line in texts]
    base_keys = [_key(line) for line in base_lines]
    # Small numbers compare faster than tuples.
    number = {}
    codes = [number.setdefault(k, len(number)) for k in keys]
    base_codes = [number.setdefault(k, len(number)) for k in base_keys]
    in_file = {}
    for tag, i1, i2, j1, j2 in _opcodes(codes, base_codes):
        if tag == 'equal' or (tag == 'replace' and i2 - i1 == j2 - j1):
            in_file.update((j1 + k, i1 + k) for k in range(i2 - i1))
    rows = [j for j, k in enumerate(base_keys) if k]
    if not rows or sum(j in in_file for j in rows) * 2 < len(rows):
        return None
    return in_file


def merge(original: bytes, base: bytes, current: bytes) -> bytes | None:
    """Apply the changes from ``base`` to ``current`` to ``original``.

    ``base`` and ``current`` are in RIPLpy's layout, ``original`` in that of the
    source file, which shows the same table as ``base``.
    """
    lines = original.splitlines(keepends=True)
    texts = [line.rstrip(b'\r\n').decode('utf-8', 'replace') for line in lines]
    base_lines = base.decode('utf-8').splitlines()
    current_lines = current.decode('utf-8').splitlines()
    in_file = _align(texts, base_lines)
    if in_file is None:
        return None  # The file is not in the format of this table.

    dropped, added = set(), _defaultdict(list)
    for tag, j1, j2, k1, k2 in _opcodes(base_lines, current_lines):
        if tag != 'equal':
            dropped.update(range(j1, j2))
            # New lines go before the next line that the file has.
            at = next((in_file[j] for j in range(j1, len(base_lines)) if j in in_file), len(lines))
            added[at].extend(current_lines[k1:k2])
    if any(j not in in_file for j in dropped if _key(base_lines[j])):
        return None
    removed = {in_file[j] for j in dropped if j in in_file}

    crlf = sum(line.endswith(b'\r\n') for line in lines) * 2 > len(lines)
    end = b'\r\n' if crlf else b'\n'
    # A row that only moved keeps its own bytes.
    moved = _defaultdict(list)
    for i in sorted(removed):
        moved[_key(texts[i])].append(lines[i] if lines[i].endswith(b'\n') else lines[i] + end)

    def row(line):
        same = moved.get(_key(line))
        return same.pop(0) if same else line.encode('utf-8') + end

    result = []
    for i in range(len(lines) + 1):
        if added.get(i):
            if result and not result[-1].endswith(b'\n'):
                result[-1] += end
            result.extend(row(line) for line in added[i])
        if i < len(lines) and i not in removed:
            result.append(lines[i])
    return b''.join(result)
