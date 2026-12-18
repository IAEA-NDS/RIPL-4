"""Write riplpy/checksums.txt, the list of every RIPL data file that was published.

    python tools/update_checksums.py /path/to/RIPL-4/github /path/to/RIPL-3

The first folder must be a full git clone of https://github.com/IAEA-NDS/RIPL-4.
Every version in its history is listed, so an older checkout is not taken for a
damaged one. RIPL-3 has no public repository. The second folder is listed as it is.
Run this again when the IAEA changes a data file.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

from riplpy.db import open_output
from riplpy.integrity import SECTIONS

OUTPUT = Path(__file__).resolve().parent.parent / 'riplpy' / 'checksums.txt'


def _git(root, *args, **kwargs):
    return subprocess.run(['git', '-C', str(root), *args], check=True, capture_output=True, **kwargs).stdout


def _entry(content, state, release, path):
    return f'{hashlib.sha256(content).hexdigest()} {len(content)} {len(content.splitlines())} {state} {release} {path}'


def _history(root):
    """Return the versions of each path, oldest first, and the paths of the newest commit."""
    versions = {}
    log = _git(root, 'log', '--reverse', '-m', '--first-parent', '--format=', '--raw', '--no-abbrev', '-z', '--no-renames',
               'HEAD', '--', *SECTIONS).decode().split('\0')
    for change, path in zip(log[::2], log[1::2]):
        blob, status = change.split()[3:5]
        if status != 'D':
            versions.setdefault(path, []).append(blob)
    current = {}
    for line in _git(root, 'ls-tree', '-r', '-z', 'HEAD', '--', *SECTIONS).decode().split('\0')[:-1]:
        info, path = line.split('\t', 1)
        current[path] = info.split()[2]
    return versions, current


def main(ripl4, ripl3):
    versions, current = _history(ripl4)
    lines = []
    for path in sorted(versions.keys() | current.keys()):
        blobs = [blob for blob in dict.fromkeys(versions.get(path, [])) if blob != current.get(path)]
        if path in current:
            blobs.append(current[path])
        for blob in blobs:
            state = 'current' if blob == current.get(path) else 'older'
            lines.append(_entry(_git(ripl4, 'cat-file', 'blob', blob), state, 'ripl4', path))
    for path in sorted(p for section in SECTIONS for p in (Path(ripl3) / section).rglob('*')):
        if path.is_file() and not path.name.startswith('.'):
            lines.append(_entry(path.read_bytes(), 'current', 'ripl3', path.relative_to(ripl3).as_posix()))
    commit = _git(ripl4, 'log', '-1', '--format=%H %cs').decode().split()
    with open_output(OUTPUT, checksum=False) as fp:
        fp.write('# Checksums of the RIPL data files, written by tools/update_checksums.py\n'
                 f'# RIPL-4: every version in https://github.com/IAEA-NDS/RIPL-4 up to commit {commit[0]}, {commit[1]}\n'
                 '# RIPL-3: the copy that RIPLpy is tested with\n'
                 '# SHA-256, bytes, lines, state, release, path\n')
        fp.write('\n'.join(lines) + '\n')
    print(f'{len(lines)} files in {OUTPUT}')


if __name__ == '__main__':
    main(*sys.argv[1:])
