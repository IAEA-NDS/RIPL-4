# -*- coding: utf-8 -*-
"""Reader and writer for the original RIPL-3 experimental GDR table.

The table ``gamma/gdr-parameters-exp.dat`` contains one Lorentzian record per
fit and may repeat a nuclide. Its peak cross sections and references differ
from the newer SLO/SMLO compilations, so this module preserves the original
schema and all fits.
"""

from dataclasses import dataclass as _dataclass
import logging as _logging
import os as _os
from typing import ClassVar as _ClassVar

import fortranformat as _ff

import riplpy.collections as _c
import riplpy.config as _config
import riplpy.db as _db
from riplpy.config import resolve_directory as _resolve_directory

_logger = _logging.getLogger(__name__)

FILE_PATH_KEY = 'gdr_parameters_exp'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)
FORTRAN_FORMAT = '(2I4,1X,A2,2I3,6F7.2,2X,A5)'
FILE_HEADER = (
    '# Experimental Giant Dipole Resonance parameters (RIPL-3)\n'
    '# Z A El N M E1 CS1 W1 E2 CS2 W2 Ref.\n'
)
_reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
_writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)


def read_ascii_file(fpath: str) -> dict:
    """Return ``Nuclide -> [fit records]`` from the fixed-width table."""
    records = {}
    unreadable = 0
    with _db.open_input(fpath) as stream:
        for line in _db.table_lines(stream):
            if line.lstrip().startswith('#'):
                continue
            try:
                values = _db.read_fortran_record(_reader, line.rstrip('\n'))
                Z, A, _el, count, modes = values[:5]
                E1, CS1, W1, E2, CS2, W2 = values[5:11]
                reference = values[11]
                n = _c.Nuclide(Z=Z, A=A)
            except (TypeError, ValueError):
                unreadable += 1
                continue
            records.setdefault(n, []).append({
                'n': n, 'N': count, 'M': modes,
                'E1': E1, 'CS1': CS1, 'W1': W1,
                'E2': E2, 'CS2': CS2, 'W2': W2,
                'reference': reference.strip() if reference else None,
            })
    _db.warn_unreadable_rows(fpath, unreadable)
    return records


def write_ascii_file(fpath: str, fits: dict) -> None:
    """Write all records in RIPL-3's original fixed-width format."""
    with _db.open_output(fpath) as stream:
        stream.write(FILE_HEADER)
        for entries in fits.values():
            for entry in entries:
                stream.write(_db.write_fortran_record(_writer, entry.as_tuple) + '\n')


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """One historical Lorentzian fit from the RIPL-3 GDR compilation."""

    n: _c.Nuclide = None
    N: int = None
    M: int = None
    E1: float = None
    CS1: float = None
    W1: float = None
    E2: float = None
    CS2: float = None
    W2: float = None
    reference: str = None

    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus (A=0 denotes natural composition)',
        'N': 'Number of fits listed for this nucleus',
        'M': 'Number of Lorentzian peaks (1 or 2)',
        'E1': 'First peak energy [MeV]',
        'CS1': 'First peak cross section [mb]',
        'W1': 'First peak full width at half maximum [MeV]',
        'E2': 'Second peak energy [MeV]',
        'CS2': 'Second peak cross section [mb]',
        'W2': 'Second peak full width at half maximum [MeV]',
        'reference': 'Reference key',
    }

    @property
    def as_tuple(self) -> tuple:
        return (self.n.Z, self.n.A, self.n.element_symbol, self.N, self.M,
                self.E1, self.CS1, self.W1, self.E2, self.CS2, self.W2,
                self.reference or '')


class Database(_db.NuclideDatabase):
    """Nuclide-indexed RIPL-3 data with every duplicate fit retained."""

    reader: object = read_ascii_file
    entry: object = Entry
    writer: object = write_ascii_file

    def __init__(self, data: dict | None = None) -> None:
        super().__init__()
        self.fits = {}
        if data:
            for n, entries in data.items():
                for item in entries if isinstance(entries, list) else [entries]:
                    entry = item if isinstance(item, Entry) else Entry(**item)
                    self.fits.setdefault(n, []).append(entry)
                    self.data.setdefault(n, entry)

    def load(self, fpath: str) -> None:
        self.data, self.fits = {}, {}
        for n, packets in type(self).reader(fpath).items():
            for packet in packets:
                entry = self.entry(**packet)
                self.fits.setdefault(n, []).append(entry)
                self.data.setdefault(n, entry)

    def get_fits(self, n) -> list:
        """Return all fits for ``n`` in file order."""
        n = self._key(n)
        if n not in self.fits:
            from riplpy.exceptions import NucleusNotFoundError
            raise NucleusNotFoundError(f'Nuclide {n!r} not found in database.')
        return list(self.fits[n])

    def filter(self, predicate=None, **kwargs):
        """Filter nuclides while retaining every source fit for each one."""
        result = super().filter(predicate, **kwargs)
        result.fits = {n: list(self.fits[n]) for n in result.data if n in self.fits}
        return result

    def filter_by_range(self, attr: str, min_val=None, max_val=None):
        """Range-filter the recommended records and retain their full fits."""
        result = super().filter_by_range(attr, min_val=min_val, max_val=max_val)
        result.fits = {n: list(self.fits[n]) for n in result.data if n in self.fits}
        return result

    def save(self, fpath: str) -> None:
        type(self).writer(fpath, self.fits)


def load(directory: str = None, file_path: str = None) -> Database:
    """Load the legacy experimental GDR dataset from a RIPL tree or file."""
    path = file_path
    if path is None:
        root = _resolve_directory(directory)
        path = _config.resolve_data_file_path(FILE_PATH_KEY, directory=root)
    db = Database()
    if not _os.path.isfile(path):
        _logger.warning('Legacy experimental GDR file not found: %s', path)
        return db
    db.load(path)
    return db
