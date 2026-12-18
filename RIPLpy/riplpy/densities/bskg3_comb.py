# -*- coding: utf-8 -*-
"""BSkG3 plus combinatorial spin-dependent nuclear level densities.

Data files (per-Z ``zXXX.tab``) provided by S. Goriely under
``densities/total/bskg3-comb/`` in the RIPL-4 release. The file format
matches the HFB level density tables, so parsing is reused.

"""

# OS
import os as _os

# Dataclasses
from dataclasses import dataclass as _dataclass
from typing import ClassVar as _ClassVar

# RIPLpy
from . import _comb_tab as _comb_tab
from . import hfb as _hfb

# ========================

__all__ = ('local_data_dir', 'Entry', 'Database', 'load', 'load_all', 'load_element')

# Relative path to database folder
local_data_dir = _os.path.join("densities", "total", "bskg3-comb")


@_dataclass
class Entry(_hfb.Entry):
    """A BSkG3 combinatorial level density, with the values its block titles give.

    The ground-state deformations repeat those of ``masses/mass-bskg3.dat``,
    rounded to two decimals. The moment of inertia is given only here; the
    RIPL-4 readme states no unit for it.
    """

    beta20: float = None
    beta22: float = None
    beta30: float = None
    beta32: float = None
    Icr: float = None

    _field_info: _ClassVar[dict] = {
        **_hfb.Entry._field_info,
        'beta20': 'Axial quadrupole deformation parameter of the ground state',
        'beta22': 'Triaxial quadrupole deformation parameter of the ground state',
        'beta30': 'Axial octupole deformation parameter of the ground state',
        'beta32': 'Triaxial octupole deformation parameter of the ground state',
        'Icr': 'Cranking moment of inertia (no unit given in the RIPL-4 readme)',
    }


class Database(_comb_tab.Database):
    """BSkG3 + combinatorial level density database (per-Z .tab files)."""

    reader: object = _hfb.read_ascii_file
    entry: object = Entry
    writer: object = _hfb.write_ascii_file
    local_data_dir: str = local_data_dir
    layout_key: str = 'densities_bskg3_comb'


def load(directory: str = None, file_path: str = None, Z: int = None) -> Database:
    """Load and return the BSkG3 combinatorial level density database."""
    return _comb_tab.load(Database, directory=directory, file_path=file_path, Z=Z)


def load_all(directory: str = None) -> Database:
    """Load all BSkG3 combinatorial level densities under ``directory``."""
    return load(directory=directory)


def load_element(Z: int, directory: str = None) -> Database:
    """Load BSkG3 combinatorial level densities for a single element."""
    return load(directory=directory, Z=Z)
