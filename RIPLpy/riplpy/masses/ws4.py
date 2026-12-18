# -*- coding: utf-8 -*-
"""Python objects that provide access to the WS4 mass model. 

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load and print the WS4 database::
       $ import riplpy.masses as masses
       $ ws4 = masses.ws4.load() # The WS4 database
       $ print(ws4.data)
    (2) Access a particular entry of the mass database using the get method::
       $ from riplpy.collections import Nuclide
       $ n = Nuclide(z=82, a=208)
       $ print(ws4.get(n))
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

# Relative path to database file
FILE_PATH_KEY = 'mass_ws4'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = "#\n#  Z   A s fl     Mexp      Err       Mth      Esh     beta2   beta4   beta6\n#                [MeV]     [MeV]     [MeV]     [MeV]                        \n#----------------------------------------------------------------------------------------------------\n"
FORTRAN_FORMAT = '(2i4,1x,a2,1x,i1,4f10.3,3f8.3)'
reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# ========================

def _shell_correction(n, Mth, column):
    """Return the Esh column unless it holds minus the binding energy.

    The readme defines the column as the shell correction energy. In the RIPL-4
    file of 18 April 2024 all 10237 values equal minus the binding energy
    implied by Mth, to within 0.02 MeV. For 208Pb that is -1635.958 MeV.
    """
    if column is None or Mth is None:
        return column
    binding = n.Z * 7.28897 + n.N * 8.07132 - Mth  # H and n mass excesses [MeV]
    return None if abs(column + binding) < 1.0 else column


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
                    'Esh': _shell_correction(n, data[6], data[7]),
                    'beta2': data[8],
                    'beta4': data[9],
                    'beta6': data[10],
                    'Esh_column': data[7],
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
            Esh = entry.Esh
            if Esh is None and _shell_correction(n, entry.Mth, entry.Esh_column) is None:
                Esh = entry.Esh_column  # Minus the binding energy, as printed.
            line = (
                n.Z,
                n.A,
                _db.table_symbol(n),
                entry.flag,
                entry.Mexp,
                entry.Err,
                entry.Mth,
                Esh,
                entry.beta2,
                entry.beta4,
                entry.beta6,
            )
            fp.write(_db.write_fortran_record(writer, line) + "\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the WS4 mass database.

    Contains theoretical atomic masses from the WS4 model along with
    experimental reference values and nuclear structure parameters.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        flag: Data quality flag
        Mexp: Experimental mass excess [MeV]
        Err: Uncertainty on mass excess [MeV]
        Mth: Calculated WS4 mass excess [MeV]
        Esh: Shell correction energy [MeV]. None when the source column holds
            minus the binding energy, as in the RIPL-4 file
        beta2: Quadrupole deformation
        beta4: Hexadecapole deformation
        beta6: Hexacontatetrapole deformation
        Esh_column: Number printed in the source column labeled Esh [MeV]
    """
    n      : _c.Nuclide = None
    flag   : int = None
    Mexp   : float = None
    Err    : float = None
    Mth    : float = None
    Esh    : float = None
    beta2  : float = None
    beta4  : float = None
    beta6  : float = None
    Esh_column: float = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus',
        'flag': 'Data quality flag',
        'Mexp': 'Experimental mass excess [MeV]',
        'Err': 'Uncertainty on mass excess [MeV]',
        'Mth': 'Calculated WS4 mass excess [MeV]',
        'Esh': 'Shell correction energy, null where the source column holds minus the binding energy [MeV]',
        'beta2': 'Quadrupole deformation',
        'beta4': 'Hexadecapole deformation',
        'beta6': 'Hexacontatetrapole deformation',
        'Esh_column': 'Number printed in the source column labeled Esh [MeV]',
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
            Esh=data['Esh'],
            beta2=data['beta2'],
            beta4=data['beta4'],
            beta6=data['beta6'],
            Esh_column=data.get('Esh_column'),
        )


class Database(_core.MassDatabase):
    """The WS4 ground state masses database. """

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
