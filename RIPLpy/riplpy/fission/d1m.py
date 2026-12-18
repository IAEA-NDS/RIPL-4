# -*- coding: utf-8 -*-
"""Python objects which provide access to the D1M HFB fission barrier database of RIPL-4.

This module reads ``barriers-d1m_lep.dat`` (Lemaitre, 2026), which contains
HFB fission barrier heights and deformation parameters obtained within the
Energy Density Functional theory with the D1M effective Gogny interaction,
extracted from the 2-dimensional least-energy path (LEP).

Python 3.10+ is expected to run this code properly.

"""

# ========================

# Dataclasses
from dataclasses import dataclass as _dataclass

# Typing
from typing import ClassVar as _ClassVar

# Functools
from functools import partial as _partial

# Fortran format
import fortranformat as _ff

# RIPLpy
import riplpy.config as _config
import riplpy.collections as _c
import riplpy.db as _db

# ========================

__all__ = ('FILE_PATH_KEY', 'LOCAL_FILE_PATH', 'FILE_HEADER', 'FORTRAN_FORMAT', 'reader', 'writer', 'read_ascii_file', 'write_ascii_file', 'Entry', 'Database', 'load')

# ========================

# Path key of the database file as defined in config.py
FILE_PATH_KEY = 'fission_barriers_d1m'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = (
    "             |        Inner            |            Outer\n"
    " Z   N   A   | Binner  B20   B22   B30 |   Bouter  B20   B22   B30\n"
)
FORTRAN_FORMAT = '(i3,2i4,2(f10.3,3f6.2))'
reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# ========================


def read_ascii_file(fpath: str) -> dict:
    """Read data from the D1M LEP ASCII file and return a dictionary."""
    d = {}
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            # Two lines of column labels
            if line.lstrip().startswith('#') or 'Inner' in line or 'Binner' in line:
                continue

            # The file is space-delimited with fixed-column data.
            try:
                Z, N, A, *values = line.split()
                (inner_e, inner_b20, inner_b22, inner_b30,
                 outer_e, outer_b20, outer_b22, outer_b30) = map(float, values)
                n = _c.Nuclide(Z=int(Z), A=int(A))
            except ValueError:
                unreadable += 1
                continue

            # The file has 11 columns: Z N A | Binner B20 B22 B30 | Bouter B20
            # B22 B30. The RIPL-4 readme omits the two B22 columns, but the
            # file's own header (and FILE_HEADER above) lists them.
            inner = {'E[MeV]': inner_e, 'B20': inner_b20, 'B22': inner_b22, 'B30': inner_b30}
            outer = {'E[MeV]': outer_e, 'B20': outer_b20, 'B22': outer_b22, 'B30': outer_b30}

            d[n] = {'n': n, 'inner': inner, 'outer': outer}
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write the database to an ASCII file in the D1M LEP layout."""
    with _db.open_output(fpath) as fp:
        fp.write(FILE_HEADER)
        for n in data.keys():
            e = data[n]
            row = (
                e.n.Z, e.n.N, e.n.A,
                e.inner['E[MeV]'], e.inner['B20'], e.inner['B22'], e.inner['B30'],
                e.outer['E[MeV]'], e.outer['B20'], e.outer['B22'], e.outer['B30'],
            )
            fp.write(_db.write_fortran_record(writer, row) + "\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the D1M HFB fission barrier database.

    Attributes:
        n: Fissioning nucleus
        inner: Inner barrier {E[MeV], B20, B22, B30}
        outer: Outer barrier {E[MeV], B20, B22, B30}
    """

    n    : _c.Nuclide = None
    inner: dict = None
    outer: dict = None

    _field_info: _ClassVar[dict] = {
        'n':     'Fissioning nucleus',
        'inner': 'Inner barrier {E[MeV], B20, B22, B30}',
        'outer': 'Outer barrier {E[MeV], B20, B22, B30}',
    }

    @property
    def as_tuple(self) -> tuple:
        return (self.n.Z, self.n.N, self.n.A,
                self.inner['E[MeV]'], self.inner['B20'], self.inner['B22'], self.inner['B30'],
                self.outer['E[MeV]'], self.outer['B20'], self.outer['B22'], self.outer['B30'])


class Database(_db.Database):
    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
