# -*- coding: utf-8 -*-
"""Python objects that provide access to the D1M mass model database.

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load and print the D1M database::
       $ import riplpy.masses as masses
       $ d1m = masses.d1m.load() # The D1M database
       $ print(d1m.data)
    (2) Access a particular entry of the mass database using the get method::
       $ from riplpy.collections import Nuclide
       $ n = Nuclide(z=82, a=208)
       $ print(d1m.get(n))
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
from . import core as _core

# ========================

__all__ = ('FILE_PATH_KEY', 'LOCAL_FILE_PATH', 'FILE_HEADER', 'FORTRAN_FORMAT', 'reader', 'writer', 'read_ascii_file', 'write_ascii_file', 'Entry', 'Database', 'load')

# ========================

# Path key of the database file as defined in config.py
FILE_PATH_KEY = 'mass_d1m'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = "#\n#  Z   A s fl     Mexp      Err       Mth    beta20   Rch\n#                [MeV]     [MeV]     [MeV]            [fm]\n#----------------------------------------------------------------------\n"
FORTRAN_FORMAT = '(2i4,1x,a2,1x,i1,3f10.3,f8.3,f8.3)'
reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# The RIPL-4 file prints this radius for 2217 nuclei from Z=5 to Z=110, 208Pb
# included; the largest other value is 6.584 fm. Its readme does not explain it.
# It is read as "not reported" and written back unchanged.
UNREPORTED_RADIUS = 9.999

# ========================

def read_ascii_file(fpath: str) -> dict:
    """Read data from an ASCII file and return a dictionary."""
    data_dict = {}
    unreadable = 0

    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            # Skip header or empty lines
            if line.startswith("#") or not line.strip():
                continue
            try:
                data = _db.read_fortran_record(reader, line)
                Z, A = data[0], data[1]
                n = _c.Nuclide(Z=Z, A=A)
                package = {
                    'n': n,
                    'flag': data[3],
                    'Mexp': data[4],
                    'Err': data[5],
                    'Mth': data[6],
                    'beta20': data[7],
                    'Rch': None if data[8] == UNREPORTED_RADIUS else data[8],
                }
                data_dict[n] = package
            except (ValueError, TypeError):
                unreadable += 1
    _db.warn_unreadable_rows(fpath, unreadable)
    return data_dict


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write ASCII file given a filename and a data dictionary."""
    with _db.open_output(fpath) as fp:
        # Write the header line
        fp.write(FILE_HEADER)
        for n, entry in data.items():
            line = (
                n.Z,
                n.A,
                _db.table_symbol(n),
                entry.flag,
                entry.Mexp,
                entry.Err,
                entry.Mth,
                entry.beta20,
                # Rows without a calculation leave the radius blank.
                UNREPORTED_RADIUS if entry.Rch is None and entry.Mth is not None else entry.Rch,
            )
            fp.write(_db.write_fortran_record(writer, line) + "\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the D1M mass database.

    Contains theoretical atomic masses from the D1M (Gogny) model along with
    experimental reference values and nuclear structure parameters.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        flag: Data quality flag
        Mexp: Experimental mass excess [MeV]
        Err: Uncertainty on mass excess [MeV]
        Mth: Calculated D1M mass excess [MeV]
        beta20: Quadrupole deformation
        Rch: Charge radius [fm], None where the source prints 9.999
    """
    n      : _c.Nuclide = None
    flag   : int = None
    Mexp   : float = None
    Err    : float = None
    Mth    : float = None
    beta20 : float = None
    Rch    : float = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus',
        'flag': 'Data quality flag',
        'Mexp': 'Experimental mass excess [MeV]',
        'Err': 'Uncertainty on mass excess [MeV]',
        'Mth': 'Calculated D1M mass excess [MeV]',
        'beta20': 'Quadrupole deformation',
        'Rch': 'Charge radius [fm]',
    }

    @classmethod
    def from_dict(cls, data: dict) -> "Entry":
        """Create an entry from a dictionary."""
        return cls(
            n=data['n'],
            flag=data['flag'],
            Mexp=data['Mexp'],
            Err=data['Err'],
            Mth=data['Mth'],
            beta20=data['beta20'],
            Rch=data['Rch'],
        )


class Database(_core.MassDatabase):
    """The D1M ground state masses database. """

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
