# -*- coding: utf-8 -*-
"""Find damaged data files by their checksums.

A missing row, a file cut exactly after a row, or a changed digit leaves a table
that can be read. Only a comparison with the original shows the damage. Each file
that RIPLpy reads is compared with

* ``checksums.txt`` in this package, which lists every published version of the
  RIPL data files, and
* a checksum file beside it, ``<name>.sha256`` or ``SHA256SUMS``, in the format
  of the programs ``sha256sum`` and ``shasum -a 256``. ``save()`` writes one for
  each table. Make one for other files to have them checked as well.

A file that agrees with neither gives a warning and is never overwritten. A file
that is in no list cannot be checked.
"""
from contextlib import contextmanager as _contextmanager
from contextvars import ContextVar as _ContextVar
from functools import lru_cache as _lru_cache
import hashlib as _hashlib
from importlib.resources import files as _files
import os as _os
import re as _re
import sys as _sys
from typing import NamedTuple as _NamedTuple
import warnings as _warnings

from riplpy.exceptions import DamagedFileWarning as _DamagedFileWarning

__all__ = ('SECTIONS', 'FOLDER_LIST', 'SUFFIX', 'check', 'checked_by_caller', 'is_checksum_file',
           'missing_files', 'published_files', 'verify', 'warn', 'warn_if_damaged')

SECTIONS = ('densities', 'fission', 'gamma', 'levels', 'masses', 'optical', 'resonances')
SUFFIX = '.sha256'
FOLDER_LIST = 'SHA256SUMS'

_NAMES = {'ripl3': 'RIPL-3 file that RIPLpy is tested with', 'ripl4': 'published RIPL-4 file'}


class _Published(_NamedTuple):
    digest: str
    size: int
    lines: int
    current: bool
    release: str


@_lru_cache(maxsize=1)
def _published() -> dict:
    """Return the versions of each published path."""
    result = {}
    with _files('riplpy').joinpath('checksums.txt').open(encoding='utf-8') as fp:
        for line in fp:
            if not line.startswith('#'):
                digest, size, lines, state, release, path = line.rstrip('\n').split(' ', 5)
                result.setdefault(path, []).append(
                    _Published(digest, int(size), int(lines), state == 'current', release))
    return result


def published_files(release: str) -> dict:
    """Return the versions of each data file of ``ripl3`` or ``ripl4`` that is in the current release."""
    return {path: [v for v in versions if v.release == release] for path, versions in _published().items()
            if any(v.current and v.release == release for v in versions)}


@_lru_cache(maxsize=1)
def _published_folders() -> dict:
    """Return the current file names of each published folder."""
    folders = {}
    for path, versions in _published().items():
        if any(v.current for v in versions):
            folder, _, name = path.rpartition('/')
            folders.setdefault(folder, set()).add(name)
    return folders


def _in_tree(path: str, known) -> str | None:
    """Return the part of ``path`` that starts with a RIPL section and is in ``known``."""
    parts = _os.path.abspath(path).replace(_os.sep, '/').split('/')
    for i, part in enumerate(parts):
        if part in SECTIONS and '/'.join(parts[i:]) in known:
            return '/'.join(parts[i:])
    return None


def is_checksum_file(name: str) -> bool:
    return name.endswith(SUFFIX) or name == FOLDER_LIST


@_lru_cache(maxsize=256)
def _read_list(path: str, state: tuple) -> dict:
    """Return the checksums for each name in a checksum file."""
    result = {}
    with open(path, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            match = _re.fullmatch(r'([0-9a-fA-F]{64}) [ *](?:\./)?(.+)', line.strip())
            if match:
                result.setdefault(match[2], set()).add(match[1].lower())
    return result


def _checksum_files(path: str):
    """Yield each checksum file that can cover ``path``, with the name of ``path`` in it and its state.

    The state is None for a checksum file that does not exist.
    """
    folder, name = _os.path.split(_os.path.realpath(path))
    for listing in (f'{name}{SUFFIX}', FOLDER_LIST):
        listing = _os.path.join(folder, listing)
        try:
            status = _os.stat(listing)
        except OSError:
            yield listing, name, None
        else:
            yield listing, name, (status.st_ino, status.st_size, status.st_mtime_ns)


def checksum_files_state(path: str) -> tuple:
    """Return a value that changes when a checksum file that can cover ``path`` is written or removed.

    A process that keeps the result of ``check()`` uses it to know when to check again.
    """
    return tuple(state for _, _, state in _checksum_files(path))


def _recorded(path: str):
    """Return the checksum file that covers ``path`` and the checksums in it, or None twice."""
    for listing, name, state in _checksum_files(path):
        if state is None:
            continue
        try:
            digests = _read_list(listing, state)
        except OSError:
            continue
        if name in digests:
            return listing, digests[name]
        if listing.endswith(SUFFIX):
            # A table that was renamed together with its checksum file
            return listing, set().union(*digests.values())
    return None, None


def check(path: str, data: bytes = None, digest: str = None, label: str = None, *, release: str = None) -> tuple:
    """Compare a file with the published and the recorded checksums.

    Args:
        path: File to check.
        data: Its content, if it is already in memory.
        digest: Its SHA-256 checksum, if it is already known.
        label: How to name the file in a message. The path by default.
        release: Limit published checksums to this RIPL release, if specified.

    Returns:
        One of ``'published'``, ``'older'`` (an earlier published version),
        ``'recorded'`` (as in the checksum file beside it), ``'changed'`` and
        ``'unknown'``, and a message for ``'changed'``.
    """
    published = _published()
    name = _in_tree(path, published) or _in_tree(_os.path.realpath(path), published)
    versions = [v for v in published.get(name, ()) if release is None or v.release == release]
    listing, recorded = _recorded(path)
    if not versions and listing is None:
        return 'unknown', None

    def content():
        if data is not None:
            return data
        with open(path, 'rb') as fp:
            return fp.read()

    if digest is None:
        checksum = _hashlib.sha256()
        if data is not None:
            checksum.update(data)
        else:
            with open(path, 'rb') as fp:
                for chunk in iter(lambda: fp.read(1 << 20), b''):
                    checksum.update(chunk)
        digest = checksum.hexdigest()

    label = label or str(path)
    for digest_of in (lambda: digest,
                      # Git for Windows can check out text files with CRLF.
                      lambda: _hashlib.sha256(content().replace(b'\r\n', b'\n')).hexdigest()):
        found = digest_of()
        matches = [v for v in versions if v.digest == found]
        if matches:
            return ('published' if any(v.current for v in matches) else 'older'), None
        if recorded and found in recorded:
            return 'recorded', None
    if listing is not None:
        if not recorded:
            return 'changed', f'{_os.path.basename(listing)} holds no checksum for {label}, so the file cannot be checked.'
        return 'changed', (f'{label} has changed since its checksum was saved in {_os.path.basename(listing)}. It may '
                           'be damaged. If the change is intended, delete the checksum.')
    latest = max(reversed(versions), key=lambda v: (v.current, v.release))
    if path.endswith('.zip'):
        size = f'It has {_os.path.getsize(path)} bytes, and the published file {latest.size}.'
    else:
        lines = len(content().splitlines())
        size = (f'It has {lines} lines, and the published file {latest.lines}.' if lines != latest.lines else
                f'Both have {lines} lines.')
    return 'changed', (f'{label} differs from the {_NAMES[latest.release]}. {size} It may be damaged, edited, or newer '
                       'than this version of RIPLpy. Compare it with the RIPL original.')


_checked = _ContextVar('checked', default=False)


@_contextmanager
def checked_by_caller():
    """Read files without a warning, because the caller checks them and passes the message on."""
    token = _checked.set(True)
    try:
        yield
    finally:
        _checked.reset(token)


def warn_if_damaged(path: str, data: bytes) -> None:
    """Check the content of a file that is about to be read."""
    if not _checked.get():
        status, message = check(path, data)
        if status == 'changed':
            warn(message)


def warn(message: str) -> None:
    """Give a warning at the line outside RIPLpy that led to it.

    Python shows a message once for each line, so a file that several readers open
    is reported once.
    """
    package = _os.path.dirname(_os.path.abspath(__file__)) + _os.sep
    level, frame = 2, _sys._getframe(1)
    while frame.f_back is not None and _os.path.abspath(frame.f_code.co_filename).startswith(package):
        level, frame = level + 1, frame.f_back
    _warnings.warn(message, _DamagedFileWarning, stacklevel=level)


def missing_files(folder: str, present) -> list:
    """Return the published files of a RIPL folder whose names are not in ``present``."""
    name = _in_tree(folder, _published_folders())
    if name is None:
        return []
    present = set(present)
    wanted = {_os.path.splitext(n)[1] for n in present}
    return sorted(n for n in _published_folders()[name] - present
                  if _os.path.splitext(n)[1] in wanted and not n.endswith('.readme'))


def verify(root: str, release: str) -> dict:
    """Compare every data file with the checksums for the selected release."""
    root = _os.path.abspath(root)
    published = published_files(release)
    result = {'release': release, 'path': root, 'ok': False, 'intact': 0, 'older': [], 'saved': [], 'changed': [],
              'missing': [], 'unknown': []}
    seen = set()
    for section in SECTIONS:
        for folder, folders, names in _os.walk(_os.path.join(root, section), followlinks=True):
            folders.sort()
            for name in sorted(names):
                if name.startswith('.') or is_checksum_file(name) or name.endswith('.tmp'):
                    continue
                path = _os.path.join(folder, name)
                relative = _os.path.relpath(path, root).replace(_os.sep, '/')
                seen.add(relative)
                status, message = check(path, label=relative, release=release)
                if status == 'published':
                    result['intact'] += 1
                elif status == 'changed':
                    result['changed'].append({'file': relative, 'message': message})
                else:
                    result[{'recorded': 'saved'}.get(status, status)].append(relative)
    result['missing'] = sorted(published.keys() - seen)
    result['ok'] = not result['changed'] and not result['missing']
    return result
