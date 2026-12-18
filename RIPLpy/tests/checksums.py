"""Checksum lists for made-up tables that stand in a RIPL folder under the name of a RIPL file."""
import hashlib
import os
from pathlib import Path


def accept(root):
    """List the checksums of all files below ``root``, so that they do not count as damaged RIPL files."""
    for folder, _, names in os.walk(root):
        names = sorted(set(names) - {'SHA256SUMS'})
        if names:
            Path(folder, 'SHA256SUMS').write_text(''.join(
                f'{hashlib.sha256(Path(folder, name).read_bytes()).hexdigest()}  {name}\n' for name in names))
