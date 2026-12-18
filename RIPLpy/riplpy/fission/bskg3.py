# -*- coding: utf-8 -*-
"""Python objects which provide access to the theoretical BSkG3 fission barrier database of the Reference Input Parameter Library (RIPL).

The BSkG3 fission barriers are microscopic HFB-based predictions (inner,
outer, and isomer sections) shipped with both the full RIPL distribution and
the RIPL-4 GitHub release (``fission/barriers-bskg3.dat``).

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load the BSkG3 fission barrier database and read an actinide::
       $ import riplpy.fission as fission
       $ from riplpy.collections import Nuclide
       $ bskg3 = fission.bskg3.load()
       $ entry = bskg3.get(Nuclide(Z=92, A=238))
       $ print(entry.inner, entry.outer1)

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
FILE_PATH_KEY = 'fission_barriers_bskg3'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = (
    "#             |        Inner            |            Outer 1         |         Outer 2           |     Isomer 1             |       Isomer 2\n"
    "# Z   N   A   |  E[MeV] B20   B22   B30 |  E[MeV] B20   B22   B30    |  E[MeV] B20   B22   B30   | E[MeV] B20   B22   B30   |   E[MeV] B20   B22   B30\n"
)
# Two file formats are shipped under RIPL-4:
#   - GitHub release: Z, N, A and five sections (Inner, Outer 1, Outer 2,
#     Isomer 1, Isomer 2) -- 23 columns total.
#   - Full RIPL-4 release: Z, N and four sections (Inner, Outer 1, Outer 2,
#     Isomer) -- 18 columns total, per ``barriers-bskg3.readme``.
# The reader autodetects which layout it is reading.
FORTRAN_FORMAT = '(i3,i4,i5,5(f10.3,3f6.2))'
reader = None  # parsing is whitespace-tolerant; fortranformat is not used
writer = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# ========================


_SECTION_FIELDS = ('E[MeV]', 'B20', 'B22', 'B30')


def _parse_section(tokens: list[str], offset: int) -> dict:
    """Read one barrier or isomer. Four zeros mean that it does not exist."""
    values = [float(token) for token in tokens[offset:offset + 4]]
    if not any(values):
        values = [None] * 4
    return dict(zip(_SECTION_FIELDS, values, strict=True))


def _section_values(section: dict | None) -> tuple:
    """Return the four numbers of a section as printed in the file."""
    return tuple((section or {}).get(name) or 0.0 for name in _SECTION_FIELDS)


def read_ascii_file(fpath: str) -> dict:
    """Read data from the BSkG3 ASCII file and return a dictionary.

    Two file layouts ship under different RIPL-4 distributions:

    * GitHub release (``barriers-bskg3.dat``, ~2449 nuclei): 23 columns laid
      out as ``Z N A`` plus five sections (Inner, Outer 1, Outer 2,
      Isomer 1, Isomer 2). Each section is ``E[MeV] B20 B22 B30``.
    * Full RIPL-4 release (``barriers-bskg3.dat``, 45 actinides): 18 columns
      laid out as ``Z N`` plus four sections (Inner, Outer 1, Outer 2,
      Isomer).

    The number of whitespace-separated tokens on each data row determines
    which layout is in effect. Lines that match neither are left out with a warning.
    """
    d = {}
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue

            tokens = line.split()

            try:
                if len(tokens) == 23:
                    # GitHub-release layout: Z, N, A + 5 sections
                    Z = int(tokens[0])
                    N = int(tokens[1])
                    A = int(tokens[2])
                    inner   = _parse_section(tokens, 3)
                    outer1  = _parse_section(tokens, 7)
                    outer2  = _parse_section(tokens, 11)
                    isomer  = _parse_section(tokens, 15)
                    isomer2 = _parse_section(tokens, 19)
                elif len(tokens) == 18:
                    # Full RIPL-4 layout: Z, N + 4 sections (no second isomer)
                    Z = int(tokens[0])
                    N = int(tokens[1])
                    A = Z + N
                    inner   = _parse_section(tokens, 2)
                    outer1  = _parse_section(tokens, 6)
                    outer2  = _parse_section(tokens, 10)
                    isomer  = _parse_section(tokens, 14)
                    isomer2 = None
                else:
                    raise ValueError('Unknown layout')
                n = _c.Nuclide(Z=Z, A=A)
            except ValueError:
                unreadable += 1
                continue

            d[n] = {
                'n': n,
                'inner': inner,
                'outer1': outer1,
                'outer2': outer2,
                'isomer': isomer,
                'isomer2': isomer2,
            }
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write the BSkG3 database to a whitespace-delimited ASCII file.

    Always emits the GitHub-release layout (Z, N, A plus five sections).
    A barrier or isomer that does not exist is written as four zeros.
    """
    with _db.open_output(fpath) as fp:
        fp.write(FILE_HEADER)
        for n in data.keys():
            e = data[n]
            parts = [f"{e.n.Z:3d}{e.n.N:4d}{e.n.A:5d}"]
            for section in (e.inner, e.outer1, e.outer2, e.isomer, e.isomer2):
                energy, b20, b22, b30 = _section_values(section)
                parts.append(f"{energy:10.3f}{b20:6.2f}{b22:6.2f}{b30:6.2f}")
            fp.write(''.join(parts) + "\n")


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the BSkG3 fission barrier database.

    Contains microscopic HFB-based fission barrier parameters from BSkG3,
    including inner, outer, and isomer saddle points with deformation. The four
    values of a barrier or isomer that does not exist are None.

    Attributes:
        n: Fissioning nucleus (Nuclide object with Z, A, N properties)
        inner: Inner barrier {E[MeV], B20, B22, B30}
        outer1: First outer barrier {E[MeV], B20, B22, B30}
        outer2: Second outer barrier {E[MeV], B20, B22, B30}
        isomer: First shape isomer {E[MeV], B20, B22, B30}
        isomer2: Second shape isomer {E[MeV], B20, B22, B30}
            (None when sourced from the 4-section legacy file)
    """

    n      : _c.Nuclide = None
    inner  : dict = None
    outer1 : dict = None
    outer2 : dict = None
    isomer : dict = None
    isomer2: dict = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Fissioning nucleus',
        'inner': 'Inner barrier {E[MeV], B20, B22, B30}',
        'outer1': 'First outer barrier {E[MeV], B20, B22, B30}',
        'outer2': 'Second outer barrier {E[MeV], B20, B22, B30}',
        'isomer': 'First shape isomer {E[MeV], B20, B22, B30}',
        'isomer2': 'Second shape isomer {E[MeV], B20, B22, B30} (None on the legacy layout)',
    }

    @property
    def as_tuple(self) -> tuple:
        """Return a tuple representation matching the ASCII file format."""
        return (self.n.Z, self.n.N, self.n.A, *(
            value for section in (self.inner, self.outer1, self.outer2, self.isomer, self.isomer2)
            for value in _section_values(section)))


class Database(_db.Database):

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
