# -*- coding: utf-8 -*-
"""Python objects that provide access to the 2020 Atomic Mass Evaluation (AME2020). 

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load and print the AME20 database::
       $ import riplpy.masses as masses
       $ ame20 = masses.ame20.load() # The AME20 database
       $ print(ame20.data)
    (2) Access a particular entry of the mass database using the get method::
       $ from riplpy.collections import Nuclide
       $ n = Nuclide(z=82, a=208)
       $ print(ame20.get(n))
    (3) 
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
FILE_PATH_KEY = 'mass_ame20'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = "#\n#  Z   A s fl     Mexp      Err\n#                 [MeV]    [MeV]\n#----------------------------------\n"
FORTRAN_FORMAT = '(2i4,1x,a2,1x,i1,2f10.3)'
reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)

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
            )
            fp.write(_db.write_fortran_record(writer, line) + "\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the AME20 mass database.

    Contains measured and recommended atomic masses from the 2020 Atomic Mass Evaluation.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        flag: Data quality flag (1=recommended, 2=measured)
        Mexp: Measured or recommended atomic mass excess [MeV]
        Err: Uncertainty on the measured or recommended mass excess [MeV]
    """
    n      : _c.Nuclide = None  # Compound nucleus
    flag   : int = None         # Data flag
    Mexp   : float = None       # Experimental or recommended atomic mass excess [MeV]
    Err    : float = None       # Error on the experimental or recommended mass excess [MeV]

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus',
        'flag': 'Data quality flag (1=recommended, 2=measured)',
        'Mexp': 'Measured or recommended atomic mass excess [MeV]',
        'Err': 'Uncertainty on the measured or recommended mass excess [MeV]',
    }

    @classmethod
    def from_dict(cls, data: dict) -> "Entry":
        """Create an entry from a dictionary."""
        return cls(
            n=data['n'],
            flag=data['flag'],
            Mexp=data['Mexp'],
            Err=data['Err'],
        )


class Database(_core.MassDatabase):
    """The AME2020 ground state masses database. """

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
