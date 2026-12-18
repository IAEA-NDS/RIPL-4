# -*- coding: utf-8 -*-
"""Parser for optical model deformation parameters (om-deformations.dat).

This module provides access to excited-level deformation parameters (beta-2, beta-3)
derived from experiments and nuclear data evaluations.

The file often lists one level several times, once per source, with different
values. For the 9.641 MeV octupole state of C-12 it gives 0.400000 from
JENDL-3.2 and 0.831482 from Kibedi. ``get()`` returns the first row in the file,
which is an accident of file order and not a recommendation. Use ``get_all()``
to see every reported value with its source.
"""

import os as _os
from dataclasses import dataclass as _dataclass
from typing import Dict, List, Optional, Tuple, ClassVar as _ClassVar

from riplpy.collections import Nuclide
from riplpy.db import Database, open_input as _open_input, table_lines as _table_lines, warn_unreadable_rows as _warn_unreadable_rows
from . import config


@_dataclass
class DeformationEntry:
    """An entry in the deformation parameters database.

    Attributes:
        Z: Atomic number
        A: Mass number
        element: Element symbol
        Ex: Excitation energy [MeV]
        spin: Spin of the excited level (None if unknown)
        parity: Parity of the excited level (+1, -1, or 0 if unknown)
        L: Order of the deformation parameter (2 for beta-2, 3 for beta-3)
        beta: Deformation parameter value
        reference: Source of the data (e.g., 'JENDL-3.2', 'ENSDF(BE2)', 'Raman')
    """
    Z: int = 0
    A: int = 0
    element: str = ''
    Ex: float = 0.0
    spin: Optional[float] = None
    parity: int = 0
    L: int = 2
    beta: float = 0.0
    reference: str = ''

    _field_info: _ClassVar[dict] = {
        'Z': 'Atomic number',
        'A': 'Mass number',
        'element': 'Element symbol',
        'Ex': 'Excitation energy [MeV]',
        'spin': 'Spin of the excited level',
        'parity': 'Parity (+1, -1, or 0 if unknown)',
        'L': 'Order of deformation (2=quadrupole, 3=octupole)',
        'beta': 'Deformation parameter value',
        'reference': 'Data source',
    }

    @property
    def is_quadrupole(self) -> bool:
        """Check if this is a quadrupole (L=2) deformation."""
        return self.L == 2

    @property
    def is_octupole(self) -> bool:
        """Check if this is an octupole (L=3) deformation."""
        return self.L == 3

    @property
    def is_ground_state(self) -> bool:
        """Check if this is for the ground state."""
        return self.Ex < 0.001  # Essentially zero

    def __repr__(self) -> str:
        par_str = '+' if self.parity > 0 else ('-' if self.parity < 0 else '?')
        spin_str = f"{self.spin}" if self.spin is not None else "?"
        return (f"DeformationEntry({self.element}-{self.A}, Ex={self.Ex:.3f}, "
                f"J={spin_str}{par_str}, L={self.L}, beta={self.beta:.4f})")


# Sources round the energy of one level differently. Values within this distance
# are treated as the same level by get() and get_all().
_LEVEL_TOLERANCE = 0.01  # MeV


class DeformationDatabase(Database):
    """Database of excited-level deformation parameters.

    This database contains beta-2 and beta-3 deformation parameters for
    collective levels, derived from experiments and nuclear data evaluations.

    ``data`` maps each (Z, A, Ex, L) to the first row in the file, and
    ``fits`` maps it to every row. Lists, filters and exports cover every row.
    """

    entry = DeformationEntry

    def __init__(self, data: Dict[Tuple[int, int, float, int], DeformationEntry] = None):
        """Initialize the deformation database.

        Args:
            data: Optional dictionary mapping (Z, A, Ex, L) -> DeformationEntry
        """
        super().__init__(data)
        self.fits = {key: [entry] for key, entry in self.data.items()}

    def __repr__(self) -> str:
        return f"<DeformationDatabase: {len(self.data)} entries, {len(self._rows())} source rows>"

    @classmethod
    def from_rows(cls, rows) -> "DeformationDatabase":
        """Build a database from entries in file order, keeping all of them."""
        result = cls()
        for entry in rows:
            key = (entry.Z, entry.A, entry.Ex, entry.L)
            result.data.setdefault(key, entry)
            result.fits.setdefault(key, []).append(entry)
        return result

    def get_fits(self, key: Tuple[int, int, float, int]) -> List[DeformationEntry]:
        """Return every source row stored under an exact (Z, A, Ex, L) key."""
        if key not in self.data:
            from riplpy.exceptions import EntryNotFoundError
            raise EntryNotFoundError(f"Deformation {key} not found in database")
        return list(self.fits.get(key) or [self.data[key]])

    def _rows(self) -> List[DeformationEntry]:
        return [entry for key in self.data for entry in self.get_fits(key)]

    def get_all(self, Z: int, A: int, Ex: float = None, L: int = None) -> List[DeformationEntry]:
        """Return every reported value for a nucleus, one per source row.

        Args:
            Z: Atomic number
            A: Mass number
            Ex: Excitation energy [MeV]. Rows within 10 keV are returned, since
                sources round the energy of one level differently. None (the
                default) returns all levels.
            L: Deformation order (2 or 3). None (the default) returns both.

        Returns:
            List of DeformationEntry objects in file order, empty when the file
            has no matching row. Compare their ``reference`` fields before
            choosing a value.
        """
        return [e for e in self._rows() if e.Z == Z and e.A == A
                and (Ex is None or abs(e.Ex - Ex) < _LEVEL_TOLERANCE)
                and (L is None or e.L == L)]

    def get(self, Z: int, A: int, Ex: float = 0.0, L: int = 2) -> DeformationEntry:
        """Get the first listed deformation for a level.

        Other sources may report a different value for the same level. Use
        :meth:`get_all` to see all of them.

        Args:
            Z: Atomic number
            A: Mass number
            Ex: Excitation energy [MeV] (default 0.0 for ground state)
            L: Deformation order (2 or 3, default 2)

        Returns:
            DeformationEntry for the specified level

        Raises:
            KeyError: If entry not found
        """
        # Try exact match first
        key = (Z, A, Ex, L)
        if key in self.data:
            return self.data[key]

        # Try finding closest Ex match
        best_key = None
        best_diff = float('inf')
        for k in self.data.keys():
            if k[0] == Z and k[1] == A and k[3] == L:
                diff = abs(k[2] - Ex)
                if diff < best_diff:
                    best_diff = diff
                    best_key = k

        if best_key is not None and best_diff < _LEVEL_TOLERANCE:
            return self.data[best_key]

        from riplpy.exceptions import NucleusNotFoundError
        levels = sorted({(e.Ex, e.L) for e in self.get_all(Z, A)})
        listed = ', '.join(f'{energy:g} MeV (L={order})' for energy, order in levels[:10])
        raise NucleusNotFoundError(
            f"No deformation for {Nuclide(Z=Z, A=A).element_symbol}-{A} at Ex={Ex} MeV with L={L}. "
            + (f"Levels of this nuclide: {listed}{', ...' if len(levels) > 10 else ''}" if levels
               else "The table has no level of this nuclide.")
        )

    def get_for_nucleus(self, Z: int, A: int) -> List[DeformationEntry]:
        """Get all deformation entries for a nucleus.

        Args:
            Z: Atomic number
            A: Mass number

        Returns:
            List of DeformationEntry objects for the nucleus, one per source
            row, so a level can appear more than once
        """
        return self.get_all(Z, A)

    def get_ground_state(self, Z: int, A: int, L: int = 2) -> Optional[DeformationEntry]:
        """Get ground state deformation for a nucleus.

        Args:
            Z: Atomic number
            A: Mass number
            L: Deformation order (default 2)

        Returns:
            DeformationEntry for ground state, or None if not found
        """
        entries = self.get_for_nucleus(Z, A)
        for e in entries:
            if e.is_ground_state and e.L == L:
                return e
        return None

    def filter_by_element(self, Z: int) -> "DeformationDatabase":
        """Filter to entries for a specific element.

        Args:
            Z: Atomic number

        Returns:
            New DeformationDatabase with filtered entries
        """
        return self.from_rows(e for e in self._rows() if e.Z == Z)

    def filter_quadrupole(self) -> "DeformationDatabase":
        """Filter to quadrupole (L=2) deformations only.

        Returns:
            New DeformationDatabase with only L=2 entries
        """
        return self.from_rows(e for e in self._rows() if e.L == 2)

    def filter_octupole(self) -> "DeformationDatabase":
        """Filter to octupole (L=3) deformations only.

        Returns:
            New DeformationDatabase with only L=3 entries
        """
        return self.from_rows(e for e in self._rows() if e.L == 3)

    def filter(self, predicate=None, **kwargs) -> "DeformationDatabase":
        """As :meth:`Database.filter`, applied to every source row."""
        if predicate is None:
            self._check_filter_keywords(kwargs)
            return self.from_rows(e for e in self._rows() if self._matches_filters(None, e, **kwargs))
        return self.from_rows(e for e in self._rows() if predicate(e))

    def filter_by_range(self, attr: str, min_val=None, max_val=None) -> "DeformationDatabase":
        """As :meth:`Database.filter_by_range`, applied to every source row."""
        return self.from_rows(
            e for e in self._rows()
            if getattr(e, attr, None) is not None
            and (min_val is None or getattr(e, attr) >= min_val)
            and (max_val is None or getattr(e, attr) <= max_val))

    def info(self) -> str:
        """Return detailed information about this database."""
        lines = ["Deformation Database"]
        lines.append("-" * 40)
        lines.append(f"Total entries: {len(self.data)}")
        lines.append(f"Source rows: {len(self._rows())}")

        # Count by L
        l2_count = sum(1 for k in self.data.keys() if k[3] == 2)
        l3_count = sum(1 for k in self.data.keys() if k[3] == 3)
        lines.append(f"Quadrupole (L=2): {l2_count}")
        lines.append(f"Octupole (L=3): {l3_count}")

        # Count unique nuclei
        nuclei = set((k[0], k[1]) for k in self.data.keys())
        lines.append(f"Unique nuclei: {len(nuclei)}")

        # Z range
        if self.data:
            z_min = min(k[0] for k in self.data.keys())
            z_max = max(k[0] for k in self.data.keys())
            lines.append(f"Z range: {z_min} - {z_max}")

        return "\n".join(lines)


def _parse_deformation_line(line: str) -> Optional[DeformationEntry]:
    """Parse a single line from om-deformations.dat.

    Format: (2i4,1x,a2,1x,f10.6,1x,f4.1,i3,i2,1x,f10.6,2x,a13)

    Args:
        line: A line from the deformation file

    Returns:
        DeformationEntry if valid data line, None otherwise
    """
    # Skip comment and header lines
    line = line.replace('\r', '')
    if line.startswith('#') or not line.strip():
        return None

    try:
        # Fixed-width format parsing
        # Columns: Z(1-4), A(5-8), space, El(10-11), space, Ex(13-22), space,
        #          J(24-27), P(28-30), L(31-32), space, beta(34-43), spaces, Ref(46+)

        Z = int(line[0:4].strip())
        A = int(line[4:8].strip())
        element = line[9:11].strip()
        Ex = float(line[12:22].strip())

        # Spin may be blank
        spin_str = line[23:27].strip()
        spin = float(spin_str) if spin_str else None

        parity = int(line[27:30].strip()) if line[27:30].strip() else 0
        L = int(line[30:32].strip())
        beta = float(line[33:43].strip())
        reference = line[45:].strip()

        return DeformationEntry(
            Z=Z, A=A, element=element, Ex=Ex,
            spin=spin, parity=parity, L=L, beta=beta,
            reference=reference
        )
    except (ValueError, IndexError):
        return None


def read_deformations(filepath: str) -> DeformationDatabase:
    """Read the optical model deformations file.

    Args:
        filepath: Path to om-deformations.dat

    Returns:
        DeformationDatabase with every row of the file

    Raises:
        FileNotFoundError: If the file doesn't exist
    """
    if not _os.path.exists(filepath):
        raise FileNotFoundError(f"Deformations file not found: {filepath}")

    with _open_input(filepath) as fp:
        entries = [_parse_deformation_line(line) for line in _table_lines(fp) if not line.startswith('#')]
    _warn_unreadable_rows(filepath, entries.count(None))
    return DeformationDatabase.from_rows(entry for entry in entries if entry is not None)


def load(directory: str = None, file_path: str = None) -> DeformationDatabase:
    """Load the optical model deformations database.

    Args:
        directory: RIPL directory path. If provided, constructs full path.
        file_path: Direct path to deformations file. Takes precedence over directory.

    Returns:
        DeformationDatabase with loaded entries

    Raises:
        FileNotFoundError: If the deformations file cannot be found
    """
    if file_path:
        return read_deformations(file_path)

    if directory:
        path = _os.path.join(directory, config.get_data_file_path('deformations', directory))
        return read_deformations(path)

    # Try default RIPL path
    from riplpy import config as riplpy_config
    ripl_path = riplpy_config.get_path()
    if ripl_path:
        path = _os.path.join(ripl_path, config.get_data_file_path('deformations', ripl_path))
        return read_deformations(path)

    raise FileNotFoundError(
        "Cannot locate deformations file. Please provide directory or file_path."
    )
