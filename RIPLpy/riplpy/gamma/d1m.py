# -*- coding: utf-8 -*-
"""D1M+QRPA microscopic E1 / M1 photon strength function tables (RIPL-4).

The RIPL-4 github release ships per-Z files under ``gamma/d1m/`` named
``z<NNN>_e1`` and ``z<NNN>_m1``. Each file contains many nuclei concatenated,
each separated by a header like::

     Z=  8 A= 12 E1 PSF in MeV-3 from D1M+QRPA: 01/01/2019
       E[MeV]   U=000MeV    U=002MeV   ...  U=100MeV
       0.100   3.849E-12   1.944E-10   ...
       ...

For each nucleus we store:

* ``U``     -- the photon-energy grid (column 1)
* ``fE1`` / ``fM1`` -- the cold-nucleus strength (the first strength column)
* ``T``     -- the temperature/excitation labels from the per-nucleus header
* ``fE1_T`` / ``fM1_T`` -- the full 2-D array of strengths (rows = E,
  cols = temperature/excitation labels)

The ``U`` / ``fE1`` schema matches the legacy ``gamma-strength-micro`` GSF
reader so existing user code continues to work.

"""

# OS
import os as _os

# Logging
import logging as _logging

# RIPLpy
import riplpy.collections as _c
import riplpy.db as _db
from riplpy.config import resolve_directory as _resolve_directory
from riplpy.gamma import _layout as _layout

# Module logger
_logger = _logging.getLogger(__name__)

# ========================

__all__ = ('local_data_dir', 'read_ascii_file', 'Database', 'load',
           'load_all', 'load_element')

local_data_dir = _os.path.join('gamma', 'd1m')
# RIPL-4 ships this as gamma/d1m.zip; _layout unpacks it on first use.
_DIR_CANDIDATES = (local_data_dir,)


def _parse_zheader(line: str) -> tuple[int, int] | None:
    """Extract (Z, A) from a header beginning with ``Z=`` ``A=``."""
    tokens = line.replace('=', ' = ').split()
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


def _parse_column_labels(line: str) -> list[str]:
    """Parse a column-header like ``E[MeV] U=000MeV U=002MeV ...``."""
    labels = []
    for token in line.split():
        if token.startswith('U=') or token.startswith('T=') or token.startswith('T>'):
            labels.append(token)
    return labels


def read_ascii_file(fpath: str, multipolarity: str = None) -> dict:
    """Read a per-Z D1M file containing multiple nuclei.

    Returns ``{Nuclide: package}`` with ``fE1`` fields for E1 files and
    ``fM1`` fields for M1 files.
    """
    if multipolarity is None:
        multipolarity = 'm1' if _os.path.basename(fpath).lower().endswith('_m1') else 'e1'
    multipolarity = multipolarity.lower()
    if multipolarity not in ('e1', 'm1'):
        raise ValueError("multipolarity must be 'e1' or 'm1'")
    strength_field = f'f{multipolarity.upper()}'
    d: dict = {}
    with _db.open_input(fpath) as fp:
        lines = _db.table_lines(fp)

    n = None
    pkt = None
    labels: list[str] = []
    awaiting_columns = False
    unreadable = 0

    for raw in lines:
        line = raw.rstrip('\n')
        if 'Z=' in line:
            # Flush the previous nucleus first
            if pkt is not None:
                d[n] = pkt
            zaheader = _parse_zheader(line)
            if zaheader is None:
                # The rows that follow belong to an unknown nuclide.
                pkt = None
                unreadable += 1
                continue
            Z, A = zaheader
            n = _c.Nuclide(Z=Z, A=A)
            pkt = {'n': n, 'U': [], strength_field: [], 'T': [],
                   f'{strength_field}_T': []}
            awaiting_columns = True
            continue
        if awaiting_columns:
            # The line immediately after a Z/A header is the column header
            labels = _parse_column_labels(line)
            pkt['T'] = labels
            awaiting_columns = False
            continue
        try:
            energy, *row = map(float, line.split())
        except ValueError:
            unreadable += 1
            continue
        if pkt is None or len(row) != len(labels):
            unreadable += 1
            continue
        pkt['U'].append(energy)
        pkt[f'{strength_field}_T'].append(row)
        pkt[strength_field].append(row[0])

    # Flush the final nucleus
    if pkt is not None:
        d[n] = pkt
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


class Entry(_db.PacketEntry):
    """A D1M+QRPA microscopic E1 or M1 photon strength function entry."""

    _field_info = {
        'n': 'Nuclide whose photon strength is tabulated',
        'U': 'Photon-energy grid [MeV]',
        'fE1': 'E1 photon strength function for an initial state at zero excitation energy [MeV^-3]',
        'fE1_T': 'E1 strength, one row per photon energy and one column per label in T [MeV^-3]',
        'fM1': 'M1 photon strength function at zero temperature [MeV^-3]',
        'fM1_T': 'M1 strength, one row per photon energy and one column per label in T [MeV^-3]',
        'T': 'Column labels as printed. E1: excitation energy of the initial state, e.g. U=002MeV. '
             'M1: T=0 and T>0',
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

    def load_all(self, directory: str, multipolarity: str = 'e1') -> None:
        """Load one multipolarity across all per-element files.

        E1 and M1 tables share nuclide keys in the RIPL-4 archive. Keeping
        the selection explicit prevents a later M1 file from replacing its
        corresponding E1 entry in the database.
        """
        multipolarity = multipolarity.lower()
        if multipolarity not in ('e1', 'm1'):
            raise ValueError("multipolarity must be 'e1' or 'm1'")
        db_loc = _layout.resolve_data_dir(directory, *_DIR_CANDIDATES)
        if db_loc is None:
            _logger.warning(
                f"D1M data not found under {directory} "
                f"(looked for {local_data_dir}/ and {local_data_dir}.zip)")
            return
        for fn in sorted(_os.listdir(db_loc)):
            if not fn.lower().endswith(f'_{multipolarity}'):
                continue
            fpath = _os.path.join(db_loc, fn)
            if _os.path.isfile(fpath):
                try:
                    self.load(fpath)
                except Exception as exc:  # noqa: BLE001
                    _db.warn_unreadable_file(fpath, exc)


def load(directory: str = None, file_path: str = None) -> Database:
    """Load D1M+QRPA E1 data (whole directory or one file).

    A file named with the ``_m1`` suffix is parsed with ``fM1`` fields.
    """
    db = Database()
    if file_path is not None:
        db.load(file_path)
    else:
        directory = _resolve_directory(directory)
        db.load_all(directory)
    return db


def load_all(directory: str = None) -> Database:
    """Load D1M+QRPA E1 data from the whole directory."""
    directory = _resolve_directory(directory)
    db = Database()
    db.load_all(directory, multipolarity='e1')
    return db


def load_all_multipolarity(multipolarity: str, directory: str = None) -> Database:
    """Load all D1M+QRPA entries for the requested E1 or M1 multipolarity."""
    directory = _resolve_directory(directory)
    db = Database()
    db.load_all(directory, multipolarity=multipolarity)
    return db


def load_element(Z: int, directory: str = None,
                  multipolarity: str = 'e1') -> Database:
    """Load D1M data for a single element (E1 or M1)."""
    directory = _resolve_directory(directory)
    db = Database()
    multipolarity = multipolarity.lower()
    if multipolarity not in ('e1', 'm1'):
        raise ValueError("multipolarity must be 'e1' or 'm1'")
    db_loc = _layout.resolve_data_dir(directory, *_DIR_CANDIDATES)
    fpath = (_os.path.join(db_loc, f"z{Z:03d}_{multipolarity.lower()}")
             if db_loc else None)
    if fpath and _os.path.exists(fpath):
        db.load(fpath)
    elif not fpath or not _db.warn_if_published_missing(fpath):
        _logger.warning(f"D1M file not found: {fpath}")
    return db
