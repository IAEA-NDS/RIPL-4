# -*- coding: utf-8 -*-
"""Python objects which provide access to the HFB (Hartree-Fock-Bogoliubov) level densities
from the Reference Input Parameter Library (RIPL).

RIPL-3 LEGACY: The HFB spin-dependent level density tables
(``densities/total/level-densities-hfb/``) are a RIPL-3 legacy product. They
ship with the full RIPL distribution but are NOT part of the RIPL-4 GitHub
release, which provides the microscopic combinatorial tables instead
(``bsk14-comb``, ``bskg3-comb``, ``qrpabe``, ``thfb-comb``).
``riplpy.densities.load()`` skips this model with a warning when the directory
is absent.

The HFB level densities provide spin-dependent nuclear level densities for both
positive and negative parities. The data is stored in per-element files (zXXX.tab).

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load HFB level densities for iron:
        $ import riplpy.densities.hfb as hfb
        $ db = hfb.load_element(Z=26, directory='/path/to/RIPL-4')
        $ print(db.data)

"""

# ========================

# OS
import functools as _functools
import os as _os
import re as _re

# Dataclasses
from dataclasses import dataclass as _dataclass
from dataclasses import field as _field
from dataclasses import fields as _fields

# Typing
from typing import ClassVar as _ClassVar

# Logging
import logging as _logging

# Fortran formats
import fortranformat as _ff

# RIPLpy
import riplpy.collections as _c
import riplpy.config as _config
import riplpy.db as _db

# Module logger
_logger = _logging.getLogger(__name__)

# ========================

__all__ = ('local_data_dir', 'MAX_SPIN', 'parse_header', 'parse_title_values', 'read_ascii_file', 'ParityData', 'Entry', 'Database', 'load', 'load_all', 'load_element')

# ========================

# Relative path to database folder
local_data_dir = _os.path.join("densities", "total", "level-densities-hfb")

# Maximum spin value in the data files
MAX_SPIN = 50

# ========================


def parse_header(line: str) -> tuple:
    """Parse the header line to extract Z, A, and parity information.

    Header format: '*  Z= 26 A= 42: Positive-Parity Spin-dependent Level Density...'
    """
    # Extract Z value
    z_start = line.find('Z=') + 2
    z_end = line.find('A=') - 1
    Z = int(line[z_start:z_end].strip())

    # Extract A value
    a_start = line.find('A=') + 2
    a_end = line.find(':')
    A = int(line[a_start:a_end].strip())

    # Determine parity
    parity = 1 if 'Positive' in line else -1

    return Z, A, parity


# Values that the titles of the BSkG3 combinatorial table carry after the nuclide:
# (field, label, width). The published format is (25x,i3,3x,i3,64x,4(5x,f5.2),5x,f7.2).
TITLE_VALUES = (('beta20', 'b20', 5), ('beta22', 'b22', 5), ('beta30', 'b30', 5), ('beta32', 'b32', 5),
                ('Icr', 'Icr', 7))
_title_writer = _ff.FortranRecordWriter('(4(a5,f5.2),a5,f7.2)')


def _title_values(line: str) -> tuple:
    """Return the values in a block title, with None for a blank one or one that is not a number,
    and the number of values that are not numbers."""
    values, unreadable = {}, 0
    for name, label, width in TITLE_VALUES:
        at = line.find(f' {label}=')
        if at >= 0:
            start = at + len(label) + 2
            text = line[start:start + width].strip()
            try:
                values[name] = float(text) if text else None
            except ValueError:
                values[name] = None
                unreadable += 1
    return values, unreadable


def parse_title_values(line: str) -> dict:
    """Return the deformations and the moment of inertia in a block title, or {} if it has none.

    A blank value is None. A value that is not a number raises ValueError.
    """
    values, unreadable = _title_values(line)
    if unreadable:
        raise ValueError(f'A value in this title is not a number: {line.strip()!r}')
    return values


def _title_suffix(entry) -> str:
    """Return the title values of an entry as published, or '' if it has none."""
    values = [getattr(entry, name, None) for name, _, _ in TITLE_VALUES]
    if all(value is None for value in values):
        return ''
    labels = [f' {label}=' for _, label, _ in TITLE_VALUES]
    return _db.write_fortran_record(_title_writer, [item for pair in zip(labels, values) for item in pair])


def read_ascii_file(fpath: str) -> dict:
    """Read HFB level density data from an ASCII file and return a dictionary.

    Each file contains data for multiple isotopes of a given element, with both
    positive and negative parity blocks for each isotope.
    """
    d = {}

    current_nuclide = None
    current_parity = None
    unreadable = 0
    current_data = None
    in_data_section = False

    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            line_stripped = line.strip()

            # Skip empty lines
            if not line_stripped:
                continue

            # Check for header block start/end
            if line_stripped.startswith('*') and 'Z=' in line_stripped and 'A=' in line_stripped:
                # Parse the header
                try:
                    Z, A, parity = parse_header(line_stripped)
                except ValueError:
                    # The rows that follow belong to an unknown nuclide.
                    current_data = None
                    unreadable += 1
                    continue
                current_nuclide = _c.Nuclide(Z=Z, A=A)
                current_parity = parity
                values, bad = _title_values(line_stripped)
                unreadable += bad  # A value that is not a number is left out.

                # Initialize nuclide entry if not exists
                if current_nuclide not in d:
                    d[current_nuclide] = {
                        'n': current_nuclide,
                        'positive_parity': None,
                        'negative_parity': None,
                        'title_values': values,
                    }
                elif values != d[current_nuclide]['title_values']:
                    # Both titles of a nuclide give the same values; the first are kept.
                    unreadable += 1

                # Initialize parity data structure
                current_data = {
                    'U': [],       # Excitation energy [MeV]
                    'T': [],       # Temperature [MeV]
                    'Ncumul': [],  # Cumulative level count
                    'rho_obs': [], # Total level density
                    'rho_tot': [], # Total state density
                    'rho_J': [],   # Spin-dependent densities (list of lists)
                    'spin_labels': [],
                }
                in_data_section = False
                continue

            # Skip asterisk-only lines and column headers
            if not line_stripped.strip('*'):
                continue
            if 'U[MeV]' in line_stripped or 'RHOTOT' in line_stripped:
                if current_data and current_data['U']:
                    # The heading of this block is missing, so its nuclide is unknown.
                    current_data = None
                    unreadable += 1
                if current_data is not None:
                    current_data['spin_labels'] = _re.findall(r'\bJ=\s*(\d+(?:/2)?)(?!\S)', line)
                in_data_section = True
                continue

            # Parse data lines
            if current_nuclide is not None:
                values = (_db.read_density_row(line, len(current_data['spin_labels']))
                          if in_data_section and current_data else None)
                if values is None:
                    unreadable += 1
                    continue
                for name, value in zip(('U', 'T', 'Ncumul', 'rho_obs', 'rho_tot'), values):
                    current_data[name].append(value)
                current_data['rho_J'].append(values[5:])

                # A block is kept once it has a readable row. The first one stays when a
                # nuclide is repeated, as Bk-282 is in the T-HFB table of RIPL-4.
                parity = 'positive_parity' if current_parity == 1 else 'negative_parity'
                if d[current_nuclide][parity] is None:
                    d[current_nuclide][parity] = current_data
    _db.warn_unreadable_rows(fpath, unreadable)

    return d


@_dataclass
class ParityData:
    """Level density data for a single parity.

    Contains tabulated level densities as a function of excitation energy,
    including spin-dependent values.

    Attributes:
        U: Excitation energy grid [MeV]
        T: Nuclear temperature [MeV]
        Ncumul: Cumulative level count
        rho_obs: Total level density [MeV^-1]
        rho_tot: Total state density [MeV^-1]
        rho_J: Spin-dependent level densities [MeV^-1]
    """

    U: list = _field(default_factory=list)
    T: list = _field(default_factory=list)
    Ncumul: list = _field(default_factory=list)
    rho_obs: list = _field(default_factory=list)
    rho_tot: list = _field(default_factory=list)
    rho_J: list = _field(default_factory=list)
    spin_labels: list = _field(default_factory=list)

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'U': 'Excitation energy grid [MeV]',
        'T': 'Nuclear temperature [MeV]',
        'Ncumul': 'Cumulative level count',
        'rho_obs': 'Total level density [MeV^-1]',
        'rho_tot': 'Total state density [MeV^-1]',
        'rho_J': 'Spin-dependent level densities [MeV^-1]',
        'spin_labels': 'Spin labels as printed in the source columns',
    }

    @classmethod
    def from_dict(cls, data: dict) -> "ParityData":
        """Create a ParityData object from a dictionary."""
        if data is None:
            return None
        return cls(
            U=data.get('U', []),
            T=data.get('T', []),
            Ncumul=data.get('Ncumul', []),
            rho_obs=data.get('rho_obs', []),
            rho_tot=data.get('rho_tot', []),
            rho_J=data.get('rho_J', []),
            spin_labels=data.get('spin_labels', []),
        )

    def get_density_at_energy(self, energy: float) -> dict:
        """Get the tabulated row nearest to an excitation energy [MeV].

        No interpolation is done. The returned ``U`` is the grid point used.

        Raises:
            ValueError: If the energy lies outside the tabulated range.
        """
        if not self.U:
            return None
        if not min(self.U) <= energy <= max(self.U):
            raise ValueError(
                f"Excitation energy {energy} MeV is outside the tabulated range, "
                f"{min(self.U):g} to {max(self.U):g} MeV.")

        # Find the closest energy point
        closest_idx = min(range(len(self.U)), key=lambda i: abs(self.U[i] - energy))

        return {
            'U': self.U[closest_idx],
            'T': self.T[closest_idx],
            'Ncumul': self.Ncumul[closest_idx],
            'rho_obs': self.rho_obs[closest_idx],
            'rho_tot': self.rho_tot[closest_idx],
            'rho_J': self.rho_J[closest_idx] if self.rho_J else []
        }


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the HFB level density database.

    Contains microscopic HFB-based level densities for both parities,
    tabulated as a function of excitation energy with spin dependence.

    Attributes:
        n: Nucleus whose level density is tabulated (Nuclide object with Z, A, N properties)
        positive_parity: Level density data for positive parity states
        negative_parity: Level density data for negative parity states
    """

    n: _c.Nuclide = None
    positive_parity: ParityData = None
    negative_parity: ParityData = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n': 'Nucleus whose level density is tabulated',
        'positive_parity': 'Level density data for positive parity states',
        'negative_parity': 'Level density data for negative parity states',
    }

    def get_total_density(self, energy: float, parity: int = None) -> float:
        """Get the observable level density at the grid point nearest to an energy.

        This sums the ``rho_obs`` column, the density of levels. The ``rho_tot``
        column counts each level 2J+1 times (state density).

        Args:
            energy: Excitation energy in MeV
            parity: +1 for positive, -1 for negative, None for sum of both

        Returns:
            Level density summed over spins, in MeV^-1

        Raises:
            ValueError: If the energy lies outside the tabulated range, the
                parity is not one of the values above, or the table has no data
                for a parity that is needed.
        """
        if parity not in (None, 1, -1):
            raise ValueError(f'Use parity=1, parity=-1, or None for the sum of both, not {parity!r}.')
        result = 0.0
        for sign, name in ((1, 'positive'), (-1, 'negative')):
            if parity in (None, sign):
                block = getattr(self, f'{name}_parity')
                if block is None or not block.U:
                    raise ValueError(f'No level density of {name} parity is available for {self.n!r}.')
                result += block.get_density_at_energy(energy)['rho_obs']
        return result


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write HFB level density data to an ASCII file.

    Args:
        fpath: Path to the output file.
        data: Dictionary of Entry objects keyed by Nuclide.
    """
    # Sort entries by Z then A. This also reads every entry before fpath, which
    # may be a source file that is not read yet, is opened for writing.
    sorted_entries = sorted(data.values(), key=lambda e: (e.n.Z, e.n.A))
    _db.check_element_file(fpath, [entry.n for entry in sorted_entries])

    with _db.open_output(fpath) as fp:
        for entry in sorted_entries:
            Z, A = entry.n.Z, entry.n.A
            symbol = entry.n.element_symbol

            suffix = _title_suffix(entry)

            # Write positive parity block if present
            if entry.positive_parity is not None:
                _write_parity_block(fp, Z, A, symbol, entry.positive_parity, parity=1, suffix=suffix)

            # Write negative parity block if present
            if entry.negative_parity is not None:
                _write_parity_block(fp, Z, A, symbol, entry.negative_parity, parity=-1, suffix=suffix)


@_functools.lru_cache(maxsize=None)
def _row_format(count: int) -> str:
    """Return the printf format of a row of ``count`` values: (f7.2,f7.3,1x,1p,(count-2)e9.2)."""
    return '%7.2f%7.3f ' + '%9.2E' * (count - 2) + '\n'


def _write_parity_block(fp, Z: int, A: int, symbol: str, parity_data: "ParityData", parity: int,
                        suffix: str = '') -> None:
    """Write a single parity block to file. ``suffix`` holds the title values of BSkG3."""
    parity_str = "Positive" if parity == 1 else "Negative"

    # Published layout: title (25x,i3,3x,i3), rows (f7.2,f7.3,1x,1p,53e9.2).
    header = (f"*  Z={Z:3d} A={A:3d}: {parity_str}-Parity Spin-dependent Level Density [MeV-1] "
              f"for {symbol.upper():2s}{A:3d}{suffix}  *")
    border = "*" * (len(header))
    fp.write(f"                    {border}\n")
    fp.write(f"                    {header}\n")
    fp.write(f"                    {border}\n")

    # Write column header
    header_cols = " U[MeV]  T[MeV]  NCUMUL   RHOOBS   RHOTOT"
    labels = parity_data.spin_labels or [f'{j:02d}' for j in range(MAX_SPIN)]
    if any('/' in label for label in labels):
        header_cols += ' '
    header_cols += ''.join(f"{f'J={label}':>9s}" for label in labels)
    fp.write(header_cols + "\n")

    # Write data lines, with one format for the whole row, which is fast.
    for i in range(len(parity_data.U)):
        spins = parity_data.rho_J[i] if parity_data.rho_J and i < len(parity_data.rho_J) else []
        values = (parity_data.U[i], parity_data.T[i], parity_data.Ncumul[i], parity_data.rho_obs[i],
                  parity_data.rho_tot[i], *spins, *[0.0] * (len(labels) - len(spins)))
        fp.write(_row_format(len(values)) % values)
    fp.write("\n")


class Database(_db.NuclideDatabase):
    """The HFB level density database."""

    reader: object = read_ascii_file
    entry: object = Entry
    writer: object = write_ascii_file

    @staticmethod
    def nuclides_in(fpath: str) -> list:
        """List the nuclides of a file from its block titles, without reading the densities."""
        with _db.open_input(fpath) as fp:
            titles = [line.strip() for line in fp if 'Z=' in line and 'A=' in line]
        found = (parse_header(title) for title in titles if title.startswith('*'))
        return list(dict.fromkeys(_c.Nuclide(Z=Z, A=A) for Z, A, _ in found))

    def load(self, fpath: str) -> None:
        """Load HFB level density data from an ASCII file."""
        _data = type(self).reader(fpath)
        entry = type(self).entry
        names = {field.name for field in _fields(entry)}
        for n, data in _data.items():
            positive = ParityData.from_dict(data.get('positive_parity'))
            negative = ParityData.from_dict(data.get('negative_parity'))
            values = {name: value for name, value in data.get('title_values', {}).items() if name in names}
            self.data[n] = entry(n=n, positive_parity=positive, negative_parity=negative, **values)

    def load_all(self, directory: str) -> None:
        """Make every element available. The file of an element is read when it is first used."""
        db_loc = _config.resolve_data_dir('densities_hfb', directory)
        if not _os.path.exists(db_loc):
            _logger.warning(f"HFB level density directory not found: {db_loc}")
            return

        self._load_element_files([_os.path.join(db_loc, fn) for fn in sorted(_os.listdir(db_loc))
                                  if fn.endswith('.tab')])

    def load_element(self, Z: int, directory: str) -> None:
        """Load HFB level densities for a specific element."""
        fpath = _os.path.join(
            _config.resolve_data_dir('densities_hfb', directory),
            f"z{Z:03d}.tab",
        )
        if _os.path.exists(fpath):
            self.load(fpath)
        elif not _db.warn_if_published_missing(fpath):
            _logger.warning(f"HFB level density file not found: {fpath}")

    def save_element(self, Z: int, directory: str) -> None:
        """Save HFB level densities for a specific element to a file."""
        fpath = _os.path.join(directory, f"z{Z:03d}.tab")
        # Filter entries for this element
        element_data = self.filter(Z=Z).data
        if element_data:
            type(self).writer(fpath, element_data)

    def save_all(self, directory: str) -> None:
        """Save HFB level densities to per-element files."""
        _os.makedirs(directory, exist_ok=True)
        # Group entries by Z
        elements = set(entry.n.Z for entry in self.data.values())
        for Z in sorted(elements):
            self.save_element(Z, directory)


def load(directory: str = None, file_path: str = None, Z: int = None) -> Database:
    """Load and return HFB level density data.

    Args:
        directory: Path to the RIPL directory. If provided without Z, loads all elements.
        file_path: Direct path to a specific zXXX.tab file.
        Z: Element number. If provided with directory, loads only that element.

    Returns:
        Database: An instance of the Database class with the loaded data.
    """
    db = Database()
    if file_path is not None:
        db.load(file_path)
    elif directory is not None and Z is not None:
        db.load_element(Z, directory)
    elif directory is not None:
        db.load_all(directory)
    return db


def load_all(directory: str) -> Database:
    """Load and return the entire HFB level density database."""
    return load(directory=directory)


def load_element(Z: int, directory: str) -> Database:
    """Load and return HFB level densities for a specific element."""
    return load(directory=directory, Z=Z)
