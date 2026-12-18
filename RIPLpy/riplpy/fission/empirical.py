# -*- coding: utf-8 -*-
"""Python objects which provide access to the RIPL-4 empirical fission barrier database.

This module reads ``empirical-barriers-ripl4.dat`` (Capote & Sin, 2025), which
contains empirical double-humped fission barrier parameters: inner and outer
barrier heights and curvatures with estimated uncertainties and saddle-point
symmetry designators.

Python 3.10+ is expected to run this code properly.

"""

# ========================

# Dataclasses
from dataclasses import dataclass as _dataclass

# Typing
from typing import ClassVar as _ClassVar

# Functools
from functools import partial as _partial
from os import fspath as _fspath

# RIPLpy
import riplpy.config as _config
import riplpy.collections as _c
import riplpy.db as _db

# ========================

__all__ = ('FILE_PATH_KEY', 'LOCAL_FILE_PATH', 'FILE_HEADER', 'read_ascii_file', 'write_ascii_file', 'Entry', 'Database', 'load')

# ========================

# Path key of the database file as defined in config.py
FILE_PATH_KEY = 'fission_barriers_empirical'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

FILE_HEADER = (
    "#-----------------------------------------------------------------------\n"
    "#  Inner and outer barrier heights, widths with uncertainties are in MeV\n"
    "#  Z   A  s   Syma   Va  dVa  hwa dwa  Symb   Vb  dVb hwb dwb\n"
    "#-----------------------------------------------------------------------\n"
)

# ========================


def _parse_float(token: str):
    """Parse a token to float, returning None for a dash."""
    return None if token == '-' else _db.read_number(token)


def read_ascii_file(fpath: str) -> dict:
    """Read data from the RIPL-4 empirical-barriers ASCII file and return a dictionary.

    The file may include records with only inner-barrier information, or with
    both inner and outer barrier data. Trailing fields are treated as optional.
    """
    # The RIPL-3 table is a separate compact format (Z A symbol saddle
    # height [curvature saddle height curvature delta]). Its fields do not
    # include the RIPL-4 uncertainties, so dispatch by its name or header.
    legacy_format = _ripl3_format(fpath)
    if legacy_format == 'original':
        return _read_ripl3_file(fpath)
    if legacy_format == 'extended':
        return _read_ripl3_new_file(fpath)
    d = {}
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue
            # Tokenize on whitespace; the format is whitespace separated in
            # the data records and tolerant of optional trailing fields.
            tokens = line.split()
            try:
                n = _c.Nuclide(Z=int(tokens[0]), A=int(tokens[1]))
                s = tokens[2]
                syma = tokens[3]
                Va = _parse_float(tokens[4])
                dVa = _parse_float(tokens[5]) if len(tokens) > 5 else None
                hwa = _parse_float(tokens[6]) if len(tokens) > 6 else None
                dwa = _parse_float(tokens[7]) if len(tokens) > 7 else None
                symb = tokens[8] if len(tokens) > 8 else None
                Vb = _parse_float(tokens[9]) if len(tokens) > 9 else None
                dVb = _parse_float(tokens[10]) if len(tokens) > 10 else None
                hwb = _parse_float(tokens[11]) if len(tokens) > 11 else None
                dwb = _parse_float(tokens[12]) if len(tokens) > 12 else None
            except (ValueError, IndexError):
                unreadable += 1
                continue

            d[n] = {
                'n': n, 's': s,
                'syma': syma, 'Va': Va, 'dVa': dVa, 'hwa': hwa, 'dwa': dwa,
                'symb': symb, 'Vb': Vb, 'dVb': dVb, 'hwb': hwb, 'dwb': dwb,
            }
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def _ripl3_format(fpath: str) -> str | None:
    """Identify the legacy empirical table from its name or header.

    The two RIPL-3 tables have well-known filenames, but callers may pass an
    explicitly selected or copied file under another name. Their headers
    carry enough schema information to retain the original fields in that
    case. An unmarked file keeps the RIPL-4 default because the short rows
    overlap between the generations.
    """
    basename = _fspath(fpath).replace('\\', '/').rsplit('/', 1)[-1].lower()
    if basename == 'empirical-barriers.dat':
        return 'original'
    if basename == 'empirical-barriers-new.dat':
        return 'extended'

    header = []
    try:
        with _db.open_input(fpath) as stream:
            for line in stream:
                if line.lstrip().startswith('#'):
                    header.append(line.lower())
                elif line.strip():
                    break
    except OSError:
        return None
    text = ' '.join(header)
    if 'those marked * are 3h' in text or 'ripl-3 extended' in text:
        return 'extended'
    if 'deltaf' in text or 'ripl-3' in text:
        return 'original'
    return None


def _read_ripl3_file(fpath: str) -> dict:
    """Read the original RIPL-3 empirical fission barrier table."""
    d = {}
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue
            tokens = line.split()
            try:
                n = _c.Nuclide(Z=int(tokens[0]), A=int(tokens[1]))
                symbol = tokens[2]
                # Common single-humped RIPL-3 row: Z A El saddle Va.
                syma = tokens[3]
                Va = _parse_float(tokens[4])
                hwa = _parse_float(tokens[5]) if len(tokens) > 5 else None
                symb = tokens[6] if len(tokens) > 6 else None
                Vb = _parse_float(tokens[7]) if len(tokens) > 7 else None
                hwb = _parse_float(tokens[8]) if len(tokens) > 8 else None
                Deltaf = _parse_float(tokens[9]) if len(tokens) > 9 else None
            except (ValueError, IndexError):
                unreadable += 1
                continue
            d[n] = {
                'n': n, 's': symbol, 'syma': syma, 'Va': Va,
                'hwa': hwa, 'symb': symb, 'Vb': Vb, 'hwb': hwb,
                'Deltaf': Deltaf,
            }
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def _read_ripl3_new_file(fpath: str) -> dict:
    """Read the second RIPL-3 barrier table, including optional third humps."""
    d = {}
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            tokens = line.split()
            three_humped = tokens[0] == '*'
            offset = 1 if three_humped else 0
            try:
                n = _c.Nuclide(Z=int(tokens[offset]), A=int(tokens[offset + 1]))
                symbol, syma = tokens[offset + 2:offset + 4]
                Va = _parse_float(tokens[offset + 4])
                # The inner barrier ends at the symmetry code of the outer one.
                tail = tokens[offset + 5:]
                code = next((i for i, token in enumerate(tail) if token[0].isalpha()), len(tail))
                inner = [_parse_float(x) for x in tail[:code]]
                symb = tail[code] if code < len(tail) else None
                values = [_parse_float(x) for x in tail[code + 1:]]
            except (ValueError, IndexError):
                unreadable += line.lstrip(' *')[:1].isdigit()
                continue

            dVa = inner[0] if inner else None
            hwa = inner[1] if len(inner) > 1 else None
            dwa = inner[2] if len(inner) > 2 else None
            Vb = values[0] if len(values) > 0 else None
            dVb = values[1] if len(values) > 1 else None
            hwb = values[2] if len(values) > 2 else None
            # RIPL-3 rows with a third hump may optionally include d(hwb)
            # before Vc. Presence is determined by the row's remaining width.
            has_third = three_humped and len(values) >= 6
            dwb = None
            if has_third and len(values) == 6:
                Vc, dVc, hwc = values[3:6]
                dwc = None
            elif has_third and len(values) == 7:
                dwb = values[3]
                Vc, dVc, hwc = values[4:7]
                dwc = None
            elif has_third and len(values) >= 8:
                dwb = values[3]
                Vc, dVc, hwc, dwc = values[4:8]
            else:
                dwb = values[3] if len(values) > 3 else None
                Vc = dVc = hwc = dwc = None

            d[n] = {
                'n': n, 's': symbol, 'syma': syma, 'Va': Va,
                'dVa': dVa, 'hwa': hwa, 'dwa': dwa,
                'symb': symb, 'Vb': Vb, 'dVb': dVb, 'hwb': hwb,
                'dwb': dwb, 'Vc': Vc, 'dVc': dVc, 'hwc': hwc,
                'dwc': dwc, 'three_humped': three_humped,
            }
    _db.warn_unreadable_rows(fpath, unreadable)
    return d


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write the database to an ASCII file using a whitespace-separated layout."""
    with _db.open_output(fpath) as fp:
        fp.write(FILE_HEADER)
        for n in data.keys():
            e = data[n]
            line = f"{e.n.Z:4d}{e.n.A:4d} {e.s or e.n.element_symbol:<2s}  "
            line += f" {(e.syma or '  '):<2s}{(e.Va if e.Va is not None else 0.0):8.2f}{(e.dVa if e.dVa is not None else 0.0):4.1f}"
            if e.hwa is not None:
                line += f"{e.hwa:5.2f}{(e.dwa if e.dwa is not None else 0.0):5.2f}"
            if e.Vb is not None or e.symb:
                line += f"  {(e.symb or '  '):<2s}{(e.Vb if e.Vb is not None else 0.0):8.2f}{(e.dVb if e.dVb is not None else 0.0):4.1f}"
                if e.hwb is not None:
                    line += f"{e.hwb:5.2f}{(e.dwb if e.dwb is not None else 0.0):5.2f}"
            fp.write(line + "\n")


def write_ripl3_ascii_file(fpath: str, data: dict) -> None:
    """Write the original whitespace-delimited RIPL-3 barrier records."""
    with _db.open_output(fpath) as fp:
        fp.write('# RIPL-3 empirical fission barriers\n')
        for entry in data.values():
            def token(value):
                return '-' if value is None else f'{value:.10g}'

            fields = [
                str(entry.n.Z), str(entry.n.A),
                entry.s or entry.n.element_symbol, entry.syma or '-',
                token(entry.Va),
            ]
            if any(value is not None for value in
                   (entry.hwa, entry.symb, entry.Vb, entry.hwb, entry.Deltaf)):
                fields.append(token(entry.hwa))
                fields.append(entry.symb or '-')
                fields.append(token(entry.Vb))
                fields.append(token(entry.hwb))
                if entry.Deltaf is not None:
                    fields.append(token(entry.Deltaf))
            fp.write(' '.join(fields) + '\n')


def write_ripl3_new_ascii_file(fpath: str, data: dict) -> None:
    """Write the RIPL-3 extended barrier rows, including marked third humps."""
    with _db.open_output(fpath) as fp:
        fp.write('# RIPL-3 extended empirical fission barriers\n')
        for entry in data.values():
            def token(value):
                return '-' if value is None else f'{value:.10g}'

            fields = (['*'] if entry.three_humped else []) + [
                str(entry.n.Z), str(entry.n.A),
                entry.s or entry.n.element_symbol, entry.syma or '-',
                token(entry.Va),
            ]
            if entry.dVa is not None:
                fields.append(token(entry.dVa))
            if entry.hwa is not None or entry.dwa is not None:
                if entry.dVa is None:
                    fields.append('-')
                fields.append(token(entry.hwa))
                if entry.dwa is not None:
                    fields.append(token(entry.dwa))
            if any(value is not None for value in
                   (entry.symb, entry.Vb, entry.dVb, entry.hwb, entry.dwb,
                    entry.Vc, entry.dVc, entry.hwc, entry.dwc)):
                fields.append(entry.symb or '-')
                fields.extend(token(value) for value in
                              (entry.Vb, entry.dVb, entry.hwb))
                if entry.dwb is not None:
                    fields.append(token(entry.dwb))
                if any(value is not None for value in
                       (entry.Vc, entry.dVc, entry.hwc, entry.dwc)):
                    fields.extend(token(value) for value in
                                  (entry.Vc, entry.dVc, entry.hwc))
                    if entry.dwc is not None:
                        fields.append(token(entry.dwc))
            fp.write(' '.join(fields) + '\n')


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the RIPL-4 empirical fission barrier database.

    Attributes:
        n: Fissioning nucleus
        s: Element symbol
        syma: Inner saddle-point symmetry (S, GA, MA)
        Va: Inner barrier height [MeV]
        dVa: Inner barrier height uncertainty [MeV]
        hwa: Inner barrier curvature [MeV]
        dwa: Inner barrier curvature uncertainty [MeV]
        symb: Outer saddle-point symmetry (S, GA, MA)
        Vb: Outer barrier height [MeV]
        dVb: Outer barrier height uncertainty [MeV]
        hwb: Outer barrier curvature [MeV]
        dwb: Outer barrier curvature uncertainty [MeV]
    """

    n   : _c.Nuclide = None
    s   : str   = None
    syma: str   = None
    Va  : float = None
    dVa : float = None
    hwa : float = None
    dwa : float = None
    symb: str   = None
    Vb  : float = None
    dVb : float = None
    hwb : float = None
    dwb : float = None
    Deltaf: float = None
    Vc: float = None
    dVc: float = None
    hwc: float = None
    dwc: float = None
    three_humped: bool = False

    # Backwards-compatibility aliases (older API used Ea/Eb).
    @property
    def Ea(self) -> float:
        return self.Va

    @property
    def Eb(self) -> float:
        return self.Vb

    _field_info: _ClassVar[dict] = {
        'n':    'Fissioning nucleus',
        's':    'Element symbol',
        'syma': 'Inner saddle-point symmetry (S/GA/MA)',
        'Va':   'Inner barrier height [MeV]',
        'dVa':  'Uncertainty on Va [MeV]',
        'hwa':  'Inner barrier curvature [MeV]',
        'dwa':  'Uncertainty on hwa [MeV]',
        'symb': 'Outer saddle-point symmetry (S/GA/MA)',
        'Vb':   'Outer barrier height [MeV]',
        'dVb':  'Uncertainty on Vb [MeV]',
        'hwb':  'Outer barrier curvature [MeV]',
        'dwb':  'Uncertainty on hwb [MeV]',
        'Deltaf': 'RIPL-3 pairing correlation at the fission saddle [MeV]',
        'Vc': 'Third-hump barrier height [MeV] (RIPL-3 extended table)',
        'dVc': 'Third-hump barrier-height uncertainty [MeV]',
        'hwc': 'Third-hump curvature [MeV]',
        'dwc': 'Third-hump curvature uncertainty [MeV]',
        'three_humped': 'Whether the RIPL-3 record is marked as three-humped',
    }

    @property
    def as_tuple(self) -> tuple:
        return (self.n.Z, self.n.A, self.s or self.n.element_symbol,
                self.syma, self.Va, self.dVa, self.hwa, self.dwa,
                self.symb, self.Vb, self.dVb, self.hwb, self.dwb,
                self.Deltaf, self.Vc, self.dVc, self.hwc, self.dwc,
                self.three_humped)


class Database(_db.Database):
    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file

    _legacy_format = None

    def load(self, fpath: str) -> None:
        legacy_format = _ripl3_format(fpath)
        super().load(fpath)
        self._legacy_format = legacy_format

    def filter(self, predicate=None, **kwargs):
        result = super().filter(predicate, **kwargs)
        result._legacy_format = self._legacy_format
        return result

    def filter_by_range(self, attr, min_val=None, max_val=None):
        result = super().filter_by_range(attr, min_val, max_val)
        result._legacy_format = self._legacy_format
        return result

    def save(self, fpath: str) -> None:
        basename = _fspath(fpath).replace('\\', '/').rsplit('/', 1)[-1].lower()
        layout = {
            'empirical-barriers.dat': 'original',
            'empirical-barriers-new.dat': 'extended',
        }.get(basename, self._legacy_format)
        if layout == 'original':
            write_ripl3_ascii_file(fpath, self.data)
        elif layout == 'extended':
            write_ripl3_new_ascii_file(fpath, self.data)
        else:
            type(self).writer(fpath, self.data)

    @property
    def heights(self) -> list:
        """Return the inner/outer barrier heights as a list of (Z, A, Va, Vb)."""
        ret = []
        for n in self.data.keys():
            ret.append((n.Z, n.A, self.data[n].Va, self.data[n].Vb))
        return ret

    @property
    def curvatures(self) -> list:
        """Return the inner/outer barrier curvatures as a list of (Z, A, hwa, hwb)."""
        ret = []
        for n in self.data.keys():
            ret.append((n.Z, n.A, self.data[n].hwa, self.data[n].hwb))
        return ret

    def first_barrier(self, n: _c.Nuclide) -> float:
        return self.data[n].Va

    def second_barrier(self, n: _c.Nuclide) -> float:
        return self.data[n].Vb


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
