# -*- coding: utf-8 -*-
"""Locate RIPL-4 gamma data across the layouts it is distributed in.

The IAEA RIPL-4 distribution is treated as immutable, and its gamma section
does not match the layout earlier working copies used:

* Bulk per-nucleus datasets ship as zip archives -- ``gamma/d1m.zip``,
  ``gamma/smlo_E1.zip``, ``gamma/smlo_M1.zip`` -- rather than as unpacked
  directories.
* The GDR parameter tables sit flat at ``gamma/``; unpacked working copies
  filed them under ``gamma/gdr_parameters_exp_new/`` and
  ``gamma/gdr_parameters_exp&systematics/``.

Readers call the helpers here with every layout they accept, newest first,
instead of hardcoding one. Both a pristine RIPL-4 checkout and a previously
reorganized tree therefore work, and neither is privileged.

Archives are never unpacked in place: the RIPL-4 tree may be read-only, and
writing into it would dirty a user's checkout. They are extracted once into a
cache directory -- ``$RIPLPY_CACHE``, else ``~/.cache/riplpy``. Each entry is
named after the SHA-256 checksum of its archive, so installations with
different contents never share an entry and a changed archive gets a new one.
Entries are published by renaming a finished directory, so an interrupted or
concurrent extraction is never visible to a reader. Each folder of an entry has a
list of checksums, so that later damage to an unpacked table is noticed. Old entries are not
deleted; remove the cache directory to reclaim the space.
"""

# Checksums
from functools import lru_cache as _lru_cache
import hashlib as _hashlib

# OS
import os as _os
import tempfile as _tempfile

# Logging
import logging as _logging

# Zip archives
import zipfile as _zipfile

# RIPLpy
from riplpy import integrity as _integrity

# ========================

_logger = _logging.getLogger(__name__)

__all__ = ('resolve_data_file', 'resolve_data_dir', 'cache_root')


def cache_root() -> str:
    """Return the directory used to unpack RIPL-4 archives."""
    env = _os.environ.get('RIPLPY_CACHE')
    if env:
        return _os.path.expanduser(env)
    return _os.path.join(_os.path.expanduser('~'), '.cache', 'riplpy')


def resolve_data_file(root: str, *rel_candidates: str) -> str | None:
    """Return the first candidate that exists as a file beneath ``root``.

    Args:
        root: The RIPL-4 root directory.
        rel_candidates: Relative paths to try, in preference order.

    Returns:
        The absolute path of the first match, or None when none exist.
    """
    for rel in rel_candidates:
        if not rel:
            continue
        path = _os.path.join(root, rel)
        if _os.path.isfile(path):
            return path
    return None


def _is_safe_member(name: str) -> bool:
    """Reject archive members that would escape the extraction directory."""
    if _os.path.isabs(name) or name.startswith('/'):
        return False
    parts = _os.path.normpath(name).split(_os.sep)
    return '..' not in parts


def _signature(path: str) -> tuple:
    """Identify one state of a file on disk, to notice a change without hashing."""
    stat = _os.stat(path)
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@_lru_cache(maxsize=32)
def _archive_digest(path: str, signature: tuple) -> str:
    """Return the SHA-256 checksum of an archive, hashing it once per state."""
    checksum = _hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


def _payload(entry: str, expect: str) -> str:
    """Return the archive's top-level folder, or the entry when it has none."""
    folder = _os.path.join(entry, expect)
    return folder if _os.path.isdir(folder) else entry


def _write_checksums(top: str) -> None:
    """List the checksums of the files in each folder below ``top``."""
    for folder, _, names in _os.walk(top):
        lines = []
        for name in sorted(names):
            with open(_os.path.join(folder, name), 'rb') as fh:
                lines.append(f'{_hashlib.sha256(fh.read()).hexdigest()}  {name}\n')
        if lines:
            with open(_os.path.join(folder, _integrity.FOLDER_LIST), 'w', encoding='utf-8', newline='\n') as fh:
                fh.writelines(lines)


def _extract_archive(archive: str, dest_parent: str, expect: str) -> str | None:
    """Unpack ``archive`` beneath ``dest_parent`` and return the payload directory.

    The cache entry is ``<expect>-<sha256 of the archive>-v2``. An existing entry
    is complete and belongs to this exact archive, so it is returned as is.
    """
    try:
        signature = _signature(archive)
        digest = _archive_digest(archive, signature)
        status, message = _integrity.check(archive, digest=digest)
        if status == 'changed':
            _integrity.warn(message)
        entry = _os.path.join(dest_parent, f'{expect}-{digest}-v2')
        if _os.path.isdir(entry):
            return _payload(entry, expect)

        _logger.info(f"Unpacking {archive} into {entry} (first use; cached thereafter)")
        _os.makedirs(dest_parent, exist_ok=True)
        with _tempfile.TemporaryDirectory(prefix=f'.{expect}-', dir=dest_parent) as staging:
            staged = _os.path.join(staging, 'entry')
            _os.mkdir(staged)
            with _zipfile.ZipFile(archive) as zf:
                members = [n for n in zf.namelist() if _is_safe_member(n)]
                skipped = len(zf.namelist()) - len(members)
                if skipped:
                    _logger.warning(f"{archive}: skipped {skipped} unsafe archive member(s)")
                zf.extractall(staged, members=members)
            _write_checksums(staged)
            if _signature(archive) != signature:
                raise OSError('the archive changed while it was being unpacked')
            if not _os.listdir(staged):
                return None
            try:
                _os.rename(staged, entry)
            except OSError:
                # Another process published the same entry first.
                if not _os.path.isdir(entry):
                    raise
        return _payload(entry, expect)
    except (OSError, _zipfile.BadZipFile) as exc:
        _logger.warning(f"Could not unpack {archive}: {exc}")
        return None


def resolve_data_dir(root: str, *rel_candidates: str) -> str | None:
    """Return a readable directory for the first candidate that resolves.

    A candidate resolves either as a real directory beneath ``root`` or as a
    sibling ``<candidate>.zip`` archive, which is unpacked into the cache and
    the unpacked directory returned.

    Args:
        root: The RIPL-4 root directory.
        rel_candidates: Relative directory paths to try, in preference order.

    Returns:
        A directory path whose contents the caller can list, or None.
    """
    # A real directory always wins, at any candidate position.
    for rel in rel_candidates:
        if not rel:
            continue
        path = _os.path.join(root, rel)
        if _os.path.isdir(path):
            return path

    for rel in rel_candidates:
        if not rel:
            continue
        archive = _os.path.join(root, rel + '.zip')
        if _os.path.isfile(archive):
            dest_parent = _os.path.join(cache_root(), _os.path.dirname(rel) or '.')
            resolved = _extract_archive(archive, dest_parent,
                                        _os.path.basename(rel))
            if resolved is not None:
                return resolved
    return None
