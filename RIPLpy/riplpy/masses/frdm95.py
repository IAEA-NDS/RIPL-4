# -*- coding: utf-8 -*-
"""Python objects that provide access to the Finite-Range Droplet Model (FRDM 1995).

RIPL-3 LEGACY: The FRDM1995 mass table (``masses/mass-frdm95.dat``) is a
RIPL-3 legacy product. It ships with the full RIPL distribution but is NOT
part of the RIPL-4 GitHub release. The reader/writer are retained for users
with the full distribution; ``riplpy.masses.load()`` skips this model with a
warning when the data file is absent. For RIPL-4 use ``masses.frdm12``
(FRDM2012) instead.

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load and print the FRDM1995 database (requires the full RIPL release)::
       $ import riplpy.masses as masses
       $ frdm1995 = masses.frdm95.load() # The FRDM1995 database
       $ print(frdm1995.data)
    (2) Access a particular entry of the mass database using the get method::
       $ from riplpy.collections import Nuclide
       $ n = Nuclide(z=82, a=208)
       $ print(frdm1995.get(n))
    (3) 
"""

# ========================

# OS
import os as _os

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
FILE_PATH_KEY = 'mass_frdm95'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = "#\n#  Z   A s fl     Mexp      Err       Mth      Emic    beta2   beta3   beta4   beta6\n#                [MeV]     [MeV]     [MeV]     [MeV]                                \n#----------------------------------------------------------------------------------------------------\n"
FORTRAN_FORMAT   = '(2i4,1x,a2,1x,i1,4f10.3,4f8.3)'
reader   = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer   = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# ========================

def read_ascii_file(fpath: str) -> dict:
    """Read data from an ASCII file and return a dictionary. """
    # Placeholder dictionary
    d = {}
    unreadable = 0

    # Read data from file
    with _db.open_input(fpath) as fp:
        for i, line in enumerate(_db.table_lines(fp)):
            # Skip the header line(s)
            if "#" in line[0]:
                continue
            try:
                data = _db.read_fortran_record(reader, line)
                n = _c.Nuclide(Z=data[0], A=data[1])
            except (ValueError, TypeError):
                unreadable += 1
                continue
            package = {'n': n, 'flag': data[3], 'Mexp': data[4], 'Err': data[5], 'Mth': data[6], 'Emic': data[7],
                       'beta2': data[8], 'beta3': data[9], 'beta4': data[10], 'beta6': data[11],
                      }
            d[n] = package
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write ASCII file given a filename and a data dictionary. """

    # Write data to file
    with _db.open_output(fpath) as fp:
        # Write header line
        fp.write(FILE_HEADER)
        # Loop over data
        for n in data.keys():
            line = data[n].as_tuple
            fp.write(_db.write_fortran_record(writer, line)+"\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the FRDM1995 mass database.

    Contains theoretical atomic masses from the FRDM1995 model along with
    experimental reference values and nuclear structure parameters.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        flag: Data quality flag (0=no exp, 1=recommended, 2=measured)
        Mexp: Experimental mass excess [MeV]
        Err: Uncertainty on mass excess [MeV]
        Mth: Calculated FRDM1995 mass excess [MeV]
        Emic: Microscopic correction energy [MeV]
        beta2: Quadrupole deformation
        beta3: Octupole deformation
        beta4: Hexadecapole deformation
        beta6: Hexacontatetrapole deformation
    """

    n     : _c.Nuclide = None
    flag  : int        = None
    Mexp  : float      = None
    Err   : float      = None
    Mth   : float      = None
    Emic  : float      = None
    beta2 : float      = None
    beta3 : float      = None
    beta4 : float      = None
    beta6 : float      = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus',
        'flag': 'Data quality flag (0=no exp, 1=recommended, 2=measured)',
        'Mexp': 'Experimental mass excess [MeV]',
        'Err': 'Uncertainty on mass excess [MeV]',
        'Mth': 'Calculated FRDM1995 mass excess [MeV]',
        'Emic': 'Microscopic correction energy [MeV]',
        'beta2': 'Quadrupole deformation',
        'beta3': 'Octupole deformation',
        'beta4': 'Hexadecapole deformation',
        'beta6': 'Hexacontatetrapole deformation',
    }


class Database(_core.MassDatabase):
    """The FRDM1995 ground state masses database. """

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
