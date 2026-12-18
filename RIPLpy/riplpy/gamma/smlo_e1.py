# -*- coding: utf-8 -*-
"""SMLO E1 photon strength function tables (RIPL-4).

The github release ships per-nucleus E1 photoabsorption PSF tables under
``gamma/smlo_E1/`` (~8980 files) following the naming pattern
``fe1_the_<ZZZ>_<AAA>_photoabs_h_SMLO.dat``.

Each file uses the column layout::

    # Z = 8, A = 16
    # Parameters: Er1, Wr1, S1, beta
    # Col 1: photon energy E in MeV
    # Col 2-12: E1 PSF (fe1 in MeV^-3) at T=0.0..2.0 MeV in 0.2 MeV steps
    #   E         T=0.0       T=0.2  ...  T=2.0
    0.100  ...

For each nucleus we store ``U`` (the photon energy grid), ``fE1`` (cold-nucleus
column T=0.0), the temperature labels ``T``, the full 2-D array ``fE1_T``, and
the Lorentzian parameters ``Er1, Wr1, S1, beta`` extracted from the header.

"""

# OS
import os as _os

# Logging
import logging as _logging

# Re
import re as _re

# RIPLpy
import riplpy.collections as _c
import riplpy.db as _db
from riplpy.config import resolve_directory as _resolve_directory
from riplpy.gamma import _layout as _layout
from riplpy.integrity import is_checksum_file as _is_checksum_file

# Module logger
_logger = _logging.getLogger(__name__)

# ========================

__all__ = ('local_data_dir', 'read_ascii_file', 'Database', 'load',
           'load_all', 'load_nucleus')

local_data_dir = _os.path.join('gamma', 'smlo_E1')
# RIPL-4 ships this as gamma/smlo_E1.zip; _layout unpacks it on first use.
_DIR_CANDIDATES = (local_data_dir,)

_FNAME_RE = _re.compile(r"fe1_the_(\d+)_(\d+)_photoabs", _re.IGNORECASE)


def _z_a_from_filename(fn: str) -> tuple[int, int] | None:
    m = _FNAME_RE.search(fn)
    if not m:
        return None
    return int(m.group(1)), int(m.group(2))


def _parse_zheader(line: str) -> tuple[int, int] | None:
    """Parse the ``# Z = <z>, A = <a>`` header line."""
    s = line.replace('#', '').replace(',', ' ').replace('=', ' = ')
    tokens = s.split()
    Z = A = None
    i = 0
    while i < len(tokens):
        if tokens[i] == 'Z' and i + 2 < len(tokens):
            try:
                Z = int(tokens[i + 2])
            except ValueError:
                pass
        elif tokens[i] == 'A' and i + 2 < len(tokens):
            try:
                A = int(tokens[i + 2])
            except ValueError:
                pass
        i += 1
    if Z is None or A is None:
        return None
    return Z, A


# Most deformed and many spherical nuclei have a second resonance peak.
_PARAMETERS = ('Er1', 'Wr1', 'S1', 'Er2', 'Wr2', 'S2', 'beta')


def _parse_parameters(line: str) -> dict:
    """Parse ``# Parameters: Er1 = ..., Wr1 = ..., S1 = ..., [Er2 = ...,] beta = ...``."""
    out: dict = {}
    chunk = line.replace('#', '').replace(',', ' ')
    tokens = chunk.split()
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if tok.endswith('=') and i + 1 < len(tokens):
            key = tok[:-1].strip()
            out[key] = float(tokens[i + 1])
            i += 2
        elif tok in _PARAMETERS and i + 2 < len(tokens) and tokens[i + 1] == '=':
            out[tok] = float(tokens[i + 2])
            i += 3
        else:
            i += 1
    return out


def _parse_temperature_labels(line: str) -> list[str]:
    return [tok for tok in line.split() if tok.startswith('T=')]


def read_ascii_file(fpath: str) -> dict:
    """Read a single SMLO E1 per-nucleus file."""
    with _db.open_input(fpath) as fp:
        lines = _db.table_lines(fp)

    Z = A = None
    params: dict = {}
    labels: list[str] = []
    announced = unreadable = 0
    U = []
    fE1_T = []
    for raw in lines:
        line = raw.rstrip('\n')
        stripped = line.lstrip()
        if stripped.startswith('#'):
            zheader = _parse_zheader(line)
            if zheader is not None and Z is None:
                Z, A = zheader
            if 'No. of entries:' in line:
                announced = int(line.split(':')[1])
            if 'Parameters' in line:
                params = _parse_parameters(line)
            if 'T=' in line:
                lbls = _parse_temperature_labels(line)
                if lbls:
                    labels = lbls
            continue
        try:
            energy, *row = map(float, line.split())
        except ValueError:
            unreadable += 1
            continue
        if labels and len(row) != len(labels):
            unreadable += 1
            continue
        U.append(energy)
        fE1_T.append(row)
    _db.warn_unreadable_rows(fpath, max(unreadable, announced - len(U)))

    # Fallback to filename if header parsing failed
    if Z is None or A is None:
        za = _z_a_from_filename(_os.path.basename(fpath))
        if za is not None:
            Z, A = za
    if Z is None or A is None:
        raise ValueError(f"Could not infer Z, A from {fpath!r}")

    n = _c.Nuclide(Z=Z, A=A)
    fE1 = [row[0] if row else None for row in fE1_T]
    pkt = {
        'n': n, 'U': U, 'fE1': fE1, 'fE1_T': fE1_T, 'T': labels,
    }
    pkt.update({k: params.get(k) for k in _PARAMETERS})
    return {n: pkt}


class Entry(_db.PacketEntry):
    """A SMLO E1 photoabsorption photon strength function entry."""

    _field_info = {
        'n': 'Nuclide whose photon strength is tabulated',
        'U': 'Photon-energy grid [MeV]',
        'fE1': 'Cold-nucleus (T=0) E1 photon strength function [MeV^-3]',
        'fE1_T': 'Per-temperature E1 strength rows (rows = U, cols = T) [MeV^-3]',
        'T': 'Column labels of fE1_T: nuclear temperature from T=0.0 to T=2.0, in MeV',
        'Er1': 'Energy of the first SMLO peak [MeV]',
        'Wr1': 'Width of the first SMLO peak [MeV]',
        'S1': 'Strength of the first SMLO peak [TRK units]',
        'Er2': 'Energy of the second SMLO peak, null for a one-peak nucleus [MeV]',
        'Wr2': 'Width of the second SMLO peak, null for a one-peak nucleus [MeV]',
        'S2': 'Strength of the second SMLO peak, null for a one-peak nucleus [TRK units]',
        'beta': 'Quadrupole deformation parameter',
    }


class Database(_db.NuclideDatabase):

    reader: object = read_ascii_file
    entry : object = Entry
    local_data_dir: str = local_data_dir

    def load(self, fpath: str) -> None:
        data = type(self).reader(fpath)
        entry_cls = type(self).entry
        for n, pkt in data.items():
            self.data[n] = entry_cls(pkt)

    def load_all(self, directory: str) -> None:
        db_loc = _layout.resolve_data_dir(directory, *_DIR_CANDIDATES)
        if db_loc is None:
            _logger.warning(f"SMLO E1 data directory not found: {db_loc}")
            return
        for fn in sorted(_os.listdir(db_loc)):
            if fn.startswith('.') or fn.endswith('.tmp') or _is_checksum_file(fn):
                continue
            fpath = _os.path.join(db_loc, fn)
            if _os.path.isfile(fpath):
                try:
                    self.load(fpath)
                except Exception as exc:  # noqa: BLE001
                    _db.warn_unreadable_file(fpath, exc)


def load(directory: str = None, file_path: str = None) -> Database:
    db = Database()
    if file_path is not None:
        db.load(file_path)
    else:
        directory = _resolve_directory(directory)
        db.load_all(directory)
    return db


def load_all(directory: str = None) -> Database:
    return load(directory=directory)


def load_nucleus(n: _c.Nuclide, directory: str = None) -> Database:
    directory = _resolve_directory(directory)
    db = Database()
    fname = f"fe1_the_{n.Z:03d}_{n.A:03d}_photoabs_h_SMLO.dat"
    db_loc = _layout.resolve_data_dir(directory, *_DIR_CANDIDATES)
    fpath = _os.path.join(db_loc, fname) if db_loc else None
    if fpath and _os.path.exists(fpath):
        db.load(fpath)
    elif not fpath or not _db.warn_if_published_missing(fpath):
        _logger.warning(f"SMLO E1 file not found: {fpath}")
    return db
