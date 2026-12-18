
# -*- coding: utf-8 -*-
"""Python objects which provide access to the gamma-ray strength function (GSF) database of the Reference Input Parameter Library (RIPL).

The legacy ``gamma/gamma-strength-micro`` per-nucleus directory is not shipped
in the RIPL-4 GitHub release; ``load_all``/``load_nucleus`` transparently fall
back to the RIPL-4 D1M+QRPA tables under ``gamma/d1m/``.

``fE1`` units depend on the data source actually loaded:

* Legacy ``gamma-strength-micro/z<NNN>.dat`` files (RIPL-3): ``fE1`` is the
  E1 photoabsorption cross section in **mb/MeV** (the file header reads
  ``U[MeV]  fE1[mb/MeV]`` and the .readme confirms it).
* RIPL-4 D1M+QRPA fallback: ``fE1`` is the photon strength function in
  **MeV^-3**.

The reader passes the on-disk values through verbatim; convert between the
two conventions yourself if you need apples-to-apples comparisons.

Python 3.10+ is expected to run this code properly.

Examples:
    (1) Load the GSF data for a single nucleus (D1M fallback on GitHub)::
       $ import riplpy.gamma as gamma
       $ from riplpy.collections import Nuclide
       $ db = gamma.gsf.load_nucleus(Nuclide(Z=26, A=56))
       $ entry = db.get(Nuclide(Z=26, A=56))
       $ print(entry['U'][:3], entry['fE1'][:3])

"""

# ========================

# OS
import os as _os

# Logging
import logging as _logging

# Fortran format
import fortranformat as _ff

# RIPLpy
import riplpy.collections as _c
import riplpy.config as _config
import riplpy.db as _db
from riplpy.config import resolve_directory as _resolve_directory
from riplpy.gamma import _layout as _layout
from riplpy.integrity import is_checksum_file as _is_checksum_file
from . import core as _core

# Module logger
_logger = _logging.getLogger(__name__)

# ========================

__all__ = ('local_data_dir', 'FILE_HEADER', 'FORTRAN_FORMAT', 'reader', 'writer', 'read_ascii_file', 'write_ascii_file', 'Entry', 'Database', 'load')

# ========================

# Relative path to database folder
local_data_dir = _os.path.join("gamma", "gamma-strength-micro")

# ========================

LEGACY_UNIT = 'mb/MeV'  # RIPL-3 gamma-strength-micro
D1M_UNIT = 'MeV^-3'     # RIPL-4 D1M+QRPA tables used in its place

FILE_HEADER = f"  U[MeV]  fE1[{LEGACY_UNIT}]\n"
FORTRAN_FORMAT = '(f9.3,e12.3)'
reader   = _ff.FortranRecordReader(FORTRAN_FORMAT)
writer   = _ff.FortranRecordWriter(FORTRAN_FORMAT)

# ========================

def read_ascii_file(fpath: str) -> dict:
    """Read data from an ASCII file and return a dictionary. """
    d = {}
    current_nuclide = None
    package = None
    unreadable = 0

    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue

            # Check for nucleus header: "Z= XX A= YY"
            if "Z=" in line and "A=" in line:
                # Save previous isotope if exists
                if current_nuclide is not None and package is not None:
                    d[current_nuclide] = package

                # Parse new nucleus
                parts = line.split()
                Z = int(parts[1])
                A = int(parts[3])
                current_nuclide = _c.Nuclide(z=Z, a=A)
                package = {'U': [], 'fE1': [], 'fE1_unit': LEGACY_UNIT}
                continue

            # Skip header line
            if "U[MeV]" in line or "fE1" in line:
                if package is not None and f'[{D1M_UNIT}]' in line:
                    package['fE1_unit'] = D1M_UNIT
                continue

            # Parse data line
            if current_nuclide is not None:
                try:
                    data = _db.read_fortran_record(reader, line)
                    package['U'].append(data[0])
                    package['fE1'].append(data[1])
                except (ValueError, TypeError):
                    unreadable += 1

    # Save the last isotope
    if current_nuclide is not None and package is not None:
        d[current_nuclide] = package

    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def write_ascii_file(fpath: str, data: dict, n: _c.Nuclide = None) -> None:
    """Write ASCII file given a filename and data dictionary.

    Args:
        fpath: Path to output file.
        data: Dictionary of entries keyed by Nuclide.
        n: If provided, write only this nucleus. Otherwise write all.
    """
    with _db.open_output(fpath) as fp:
        # Determine which entries to write
        if n is not None:
            entries = [(n, data[n])]
        else:
            # Sort by Z then A
            entries = sorted(data.items(), key=lambda x: (x[0].Z, x[0].A))

        for nuclide, entry in entries:
            # Write nucleus header
            fp.write(f" Z=  {nuclide.Z:2d} A=  {nuclide.A:2d} {nuclide.element_symbol}\n")
            energies, strengths = (entry.U, entry.fE1) if hasattr(entry, 'U') else (
                entry['U'], entry['fE1']
            )
            unit = (entry.get('fE1_unit') if isinstance(entry, dict)
                    else getattr(entry, 'fE1_unit', None)) or LEGACY_UNIT
            # Write column header
            fp.write(FILE_HEADER.replace(LEGACY_UNIT, unit))
            for u, fE1 in zip(energies, strengths):
                # Use a normalized mantissa as in the source (1.484E-05).
                # Fortran E output starts with 0 and keeps one fewer digit.
                energy_field = ' ' * 9 if u is None else f'{u:9.3f}'
                strength_field = ' ' * 12 if fE1 is None else f'{fE1:12.3E}'
                fp.write(energy_field + strength_field + '\n')


class Entry(_core.GammaStrengthFunction, _db.NuclideDatabaseEntry):
    """An object which represents an entry in the GSF database. """
    pass


class PacketEntry(_db.PacketEntry):
    """A microscopic gamma-ray strength function (GSF) packet entry."""

    _field_info = {
        'U': 'Photon-energy grid [MeV]',
        'fE1': 'E1 strength in the unit given by fE1_unit',
        'fE1_unit': 'mb/MeV for RIPL-3 gamma-strength-micro files, MeV^-3 for the RIPL-4 D1M+QRPA tables',
    }


def _write_for_db(fpath: str, data: dict) -> None:
    """Wrapper for write_ascii_file that matches the base class save() signature."""
    write_ascii_file(fpath, data)


class Database(_db.Database):

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = _write_for_db

    def load(self, fpath: str) -> None:
        """Read gamma-ray strength (GSF) information from an ASCII file for a single entry. 
           Not this can be used in successive calls, each time adding potentially new entries to the database (self.data).
        """
        _data = type(self).reader(fpath)
        for entry in _data.keys():
            self.data[entry] = PacketEntry(_data[entry])

    def load_all(self, directory: str) -> None:
        """Load the entire gamma-ray strength function (GSF) database.

        The legacy ``gamma/gamma-strength-micro`` directory is NOT shipped in
        the RIPL-4 github release. When that directory is absent we fall back
        to the new ``gamma/d1m/`` per-Z D1M+QRPA tables (whose ``U``/``fE1``
        schema we replicate) so downstream code that relied on
        ``data[n]['U']`` and ``data[n]['fE1']`` keeps working.
        """
        db_loc = _config.resolve_data_dir('gamma_gsf', directory)
        if not _os.path.isdir(db_loc):
            db_loc = None
        if db_loc is not None:
            for fn in sorted(_os.listdir(db_loc)):
                if fn.startswith('.') or fn.endswith('.tmp') or _is_checksum_file(fn):
                    continue
                fpath = _os.path.join(db_loc, fn)
                self.load(fpath)
            return
        if not _config.in_chosen_release('gamma.gsf_d1m', directory):
            return
        # Fall back to the D1M+QRPA tables
        _logger.info(
            f"GSF legacy directory '{local_data_dir}' not present under "
            f"{directory}; falling back to the D1M+QRPA tables."
        )
        from . import d1m as _d1m
        d1m_dir = _layout.resolve_data_dir(directory, *_d1m._DIR_CANDIDATES)
        if d1m_dir is None:
            _logger.warning(
                f"D1M fallback data not found under {directory} "
                f"(looked for {_d1m.local_data_dir}/ and "
                f"{_d1m.local_data_dir}.zip)")
            return
        # E1 and M1 files share the same nuclide keys.  The legacy GSF
        # interface exposes fE1, so only ingest the E1 tables here.
        for fn in sorted(_os.listdir(d1m_dir)):
            if not fn.lower().endswith('_e1'):
                continue
            fpath = _os.path.join(d1m_dir, fn)
            if not _os.path.isfile(fpath):
                continue
            try:
                pkts = _d1m.read_ascii_file(fpath)
            except Exception as exc:  # noqa: BLE001
                _db.warn_unreadable_file(fpath, exc)
                continue
            for n, pkt in pkts.items():
                # Keep only the schema the legacy GSF database exposed
                self.data[n] = PacketEntry(
                    {'U': pkt['U'], 'fE1': pkt['fE1'], 'fE1_unit': D1M_UNIT})

    def save(self, fpath: str, entry: _c.Nuclide = None) -> None:
        """Save entries to a file.

        Args:
            fpath: Path to output file.
            entry: If provided, save only this nucleus. Otherwise save all.
        """
        write_ascii_file(fpath, self.data, entry)

    def save_all(self, directory: str) -> None:
        """Save all entries to per-element files in a directory. """
        _os.makedirs(directory, exist_ok=True)
        # Group by Z
        elements = set(n.Z for n in self.data.keys())
        for Z in sorted(elements):
            element_data = {k: v for k, v in self.data.items() if k.Z == Z}
            if element_data:
                fpath = _os.path.join(directory, f"z{Z:03d}.dat")
                write_ascii_file(fpath, element_data)

    def save_entry(self, fpath: str, entry: _c.Nuclide) -> None:
        """Save a single entry to a file. """
        write_ascii_file(fpath, self.data, entry)

    def save_entries_by_Z(self, directory: str) -> None:
        """Save each nuclide to its own file, creating the directory if needed."""
        _os.makedirs(directory, exist_ok=True)
        for entry in self.data.keys():
            fn = f"gsf_Z{entry.Z:03d}A{entry.A:03d}.dat"
            fpath = _os.path.join(directory, fn)
            self.save(fpath, entry)


def load_all(directory: str = None) -> Database:
    """Load and return the GSF database. """
    directory = _resolve_directory(directory)
    d = Database()
    d.load_all(directory)
    return d


def load_nucleus(n: _c.Nuclide, directory: str = None) -> Database:
    """Load the GSF data for a single nucleus.

    Uses the legacy ``gamma/gamma-strength-micro`` per-nucleus file when
    present; otherwise falls back to the RIPL-4 D1M+QRPA per-Z table (the
    legacy directory is not shipped in the GitHub release), mirroring
    :meth:`Database.load_all`.
    """
    directory = _resolve_directory(directory)
    d = Database()
    legacy_dir = _config.resolve_data_dir('gamma_gsf', directory)
    if not _os.path.isdir(legacy_dir):
        legacy_dir = None
    if legacy_dir:
        # RIPL-3 stores one file per element, with multiple isotope blocks
        # (z026.dat), rather than one file per nucleus.
        fpath = _os.path.join(legacy_dir, f'z{n.Z:03d}.dat')
        if _os.path.isfile(fpath):
            payload = type(d).reader(fpath).get(n)
            if payload is not None:
                d.data[n] = PacketEntry(payload)
            return d

    # Fall back to the D1M+QRPA per-Z table and extract this nuclide.
    from . import d1m as _d1m
    d1m_dir = _layout.resolve_data_dir(directory, *_d1m._DIR_CANDIDATES)
    d1m_file = (_os.path.join(d1m_dir, f"z{n.Z:03d}_e1")
                if d1m_dir else None)
    if not d1m_file or not _os.path.exists(d1m_file):
        if d1m_file and _db.warn_if_published_missing(d1m_file):
            return d
        _logger.warning(
            f"GSF data for {n} not available (no legacy file and no D1M "
            f"fallback at {d1m_file})."
        )
        return d
    pkts = _d1m.read_ascii_file(d1m_file)
    if n in pkts:
        d.data[n] = PacketEntry({'U': pkts[n]['U'], 'fE1': pkts[n]['fE1'], 'fE1_unit': D1M_UNIT})
    return d
