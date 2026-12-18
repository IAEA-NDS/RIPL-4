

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
FILE_PATH_KEY = 'levels_param'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER    = "#Constant Temperature fit results; RIPL III discrete level library; December 2021\n#  Z   A El         T        dT        U0       dU0NlevNmax  N0  Nc     Umax       Uc     Chi Fit Flag NoX  Xm  EX   sigma\n#               [MeV]     [MeV]     [MeV]     [MeV]                    [MeV]    [MeV]                         [MeV]\n#-------------------------------------------------------------------------------------------------------------------------\n"
FORTRAN_FORMAT = '(2i4,1x,a2,4(1x,f9.5),4i4,1x,f8.5,1x,f8.5,(1x,e10.3),1x,A1,1x,A1,2i4,f7.4,1x,f6.3)'
reader = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT.replace('e10.3', '1p,e10.3,0p'))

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
            # Zeros stand for values that were not determined: all four fit
            # columns where there is no temperature, and the spin cutoff
            # (the smallest one determined is 1.053).
            if data[3:7] == [0.0] * 4:
                data[3:7] = [None] * 4
            data[19] = data[19] or None
            package = {'n': n,            # Nucleus
                       'T': data[3],      # Temperature T in the CT model
                       'dT': data[4],     # Uncertainty of T
                       'U0': data[5],     # Back-shift in CT model
                       'dU0': data[6],    # Uncertainty of U0
                       'Nlev': data[7],   # Number of levels in the ENSDF data set
                       'Nmax': data[8],   # Maximum level number up to which the level scheme is complete
                       'N0': data[9],     # Minimum level number from which the fit is considered
                       'Nc': data[10],    # Number of level at which unique spin sequence ends
                       'Umax': data[11],  # Energy corresponds to Nmax
                       'Uc': data[12],    # Energy corresponds to Nc
                       'Chi': data[13],   # Measure of the quality of fit (blank if there was no fit)
                       'Fit': data[14],   # If the record comes from the fit of pre-selected nuclei, which provided the T(A) function = blank if there was no fit
                       'Flag': data[15],  # 'F' if Chi>0.05 (bad fit); blank otherwise
                       'NoX': data[16],   # Number of levels with +X, +Y, +Z ... notation (X,Y,Z... are unknown energy values)
                       'Xm': data[17],    # Level number where the first +X, +Y, +Z ... notation appears
                       'Ex': data[18],    # Level energy where the first +X, +Y, +Z ... notation appears
                       'sigma': data[19]  # Spin cut-off values extracted from the discrete level library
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
            line = list(data[n].as_tuple)
            for i in (3, 4, 5, 6, 19):
                line[i] = 0.0 if line[i] is None else line[i]
            fp.write(_db.write_fortran_record(writer, line)+"\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the Constant Temperature (CT) fit database.

    Contains CT model parameters fitted to discrete level data for
    extrapolating level densities to higher excitation energies.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        T: Nuclear temperature [MeV]. None, like dT, U0 and dU0, if there is no fit
        dT: Uncertainty on T [MeV]
        U0: Back-shift energy [MeV]
        dU0: Uncertainty on U0 [MeV]
        Nlev: Total number of ENSDF levels
        Nmax: Completeness limit (level number)
        N0: First level included in fit
        Nc: Level where unique spin sequence ends
        Umax: Energy at completeness limit [MeV]
        Uc: Energy at Nc [MeV]
        Chi: Fit quality chi-squared
        Fit: Fit flag (blank if no fit)
        Flag: 'F' if poor fit (Chi>0.05)
        NoX: Number of levels with +X notation
        Xm: First level with +X notation
        Ex: Energy of first +X level [MeV]
        sigma: Spin cutoff parameter. None if it was not determined
    """

    n    : _c.Nuclide = None
    T    : float      = None
    dT   : float      = None
    U0   : float      = None
    dU0  : float      = None
    Nlev : int        = None
    Nmax : int        = None
    N0   : int        = None
    Nc   : int        = None
    Umax : float      = None
    Uc   : float      = None
    Chi  : float      = None
    Fit  : str        = None
    Flag : str        = None
    NoX  : int        = None
    Xm   : int        = None
    Ex   : float      = None
    sigma: float      = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Target nucleus',
        'T': 'Nuclear temperature [MeV]',
        'dT': 'Uncertainty on T [MeV]',
        'U0': 'Back-shift energy [MeV]',
        'dU0': 'Uncertainty on U0 [MeV]',
        'Nlev': 'Total number of ENSDF levels',
        'Nmax': 'Completeness limit (level number)',
        'N0': 'First level included in fit',
        'Nc': 'Level where unique spin sequence ends',
        'Umax': 'Energy at completeness limit [MeV]',
        'Uc': 'Energy at Nc [MeV]',
        'Chi': 'Fit quality chi-squared',
        'Fit': 'Fit flag (blank if no fit)',
        'Flag': 'F if poor fit (Chi>0.05)',
        'NoX': 'Number of levels with +X notation',
        'Xm': 'First level with +X notation',
        'Ex': 'Energy of first +X level [MeV]',
        'sigma': 'Spin cutoff parameter (None if not determined)',
    }


class Database(_db.NuclideDatabase):
    """Database of Constant Temperature (CT) fit of nuclear level schemes. """

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
