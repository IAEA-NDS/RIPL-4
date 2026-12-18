
# ========================

# Dataclass
from dataclasses import dataclass as _dataclass

# OS
import os as _os
import re as _re

# Fortran format
import fortranformat as _ff

# Typing
from typing import ClassVar as _ClassVar

# Functools
from functools import partial as _partial

# RIPLpy
import riplpy.config as _config
import riplpy.collections as _c
import riplpy.db as _db

# ========================

# Path key of the database file as defined in config.py
FILE_PATH_KEY = 'resonances_pwave'
LOCAL_FILE_PATH = _config.get_data_file_path(FILE_PATH_KEY)

# ========================

# RIPL-4 resonance file format (S. Goriely, 18 August 2025):
#
#   (3i4, 2x, a2, 2x, i2, f5.1, 1x, a1, f10.3, 1p, 12e12.3)
#
# Columns: Z, N, A, Sym, L, J, P, Sn, D(RIPL-3), dD(RIPL-3), D(BNL), dD(BNL),
#          Gg(RIPL-3), dGg(RIPL-3), Gg(BNL), dGg(BNL), S(RIPL-3), dS(RIPL-3),
#          S(BNL), dS(BNL)
#
# Numeric fields may be left blank to indicate "no value".
FORTRAN_FORMAT = '(3i4,2x,a2,2x,i2,f5.1,1x,a1,f10.3,1p,12e12.3)'

FILE_HEADER = (
    "#  Z   N   A Sym   L  J   P     Sn      D(RIPL-3)    Err        D(BNL)       Err"
    "       Gg(RIPL-3)    Err        Gg(BNL)       Err       S(RIPL-3)     Err     "
    "   S(BNL)       Err\n"
    "# []  []  []  []  []  []  []   [MeV]      [eV]       [eV]        [eV]        [eV]"
    "        [eV]        [eV]        [eV]        [eV]        [1E-4]      [1E-4]    "
    "  [1E-4]      [1E-4]\n"
)

# Column slices (0-indexed, end-exclusive) corresponding to the FORTRAN format.
_COL_Z      = (0, 4)
_COL_N      = (4, 8)
_COL_A      = (8, 12)
_COL_SYM    = (14, 16)
_COL_L      = (18, 20)
_COL_J      = (20, 25)
_COL_P      = (26, 27)
_COL_SN     = (27, 37)
# 12 e12.3 numeric fields starting at col 37
_E_FIELDS = [(37 + 12 * i, 37 + 12 * (i + 1)) for i in range(12)]
_RIPL3_READER = _ff.FortranRecordReader(
    '(i3,1x,a2,1x,i3,2x,f3.1,2x,f6.3,2x,2(e8.2,2x),1x,'
    '2(f4.2,2x),2(f4.1,1x),2x,a4)'
)

# ========================

def _parse_int(value):
    """Parse an integer value, returning None for empty/invalid values."""
    if value is None:
        return None
    s = str(value).strip()
    if s == '':
        return None
    try:
        return int(s)
    except (ValueError, TypeError):
        return None


def _slice(line: str, span: tuple) -> str:
    """Safely slice a line within bounds."""
    start, stop = span
    return line[start:stop] if start < len(line) else ''


def _read_ripl4_records(fpath: str) -> list:
    """Read every RIPL-4 row as ``(Nuclide, packet)`` pairs."""
    records = []
    unreadable = 0

    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue
            try:
                n = _c.Nuclide(Z=int(_slice(line, _COL_Z)), A=int(_slice(line, _COL_A)))
                sym = _slice(line, _COL_SYM).strip()
                L = _db.read_number(_slice(line, _COL_L), int)
                J = _db.read_number(_slice(line, _COL_J))
                P = _slice(line, _COL_P).strip() or None
                Sn = _db.read_number(_slice(line, _COL_SN))
                (D_R3, dD_R3, D_BNL, dD_BNL, Gg_R3, dGg_R3,
                 Gg_BNL, dGg_BNL, S_R3, dS_R3, S_BNL, dS_BNL) = (
                    _db.read_number(_slice(line, span)) for span in _E_FIELDS)
            except ValueError:
                unreadable += 1
                continue
            records.append((n, {
                'n': n, 'sym': sym, 'L': L, 'Io': J, 'parity': P,
                'Bn': Sn, 'D': D_R3, 'Derr': dD_R3,
                'Gam': Gg_R3, 'Gerr': dGg_R3, 'Str': S_R3, 'Serr': dS_R3,
                'D_BNL': D_BNL, 'D_BNL_err': dD_BNL,
                'Gam_BNL': Gg_BNL, 'Gam_BNL_err': dGg_BNL,
                'Str_BNL': S_BNL, 'Str_BNL_err': dS_BNL,
                'reference': None,
            }))
    _db.warn_unreadable_rows(fpath, unreadable)
    return records


def _source_layout(fpath, default_wave=1):
    """Identify a resonance layout from its header or first record."""
    name = _os.path.basename(fpath).lower()
    wave = {'resonances0.dat': 0, 'resonances1.dat': 1}.get(name, default_wave)
    legacy_name = name in ('resonances0.dat', 'resonances1.dat')
    with _db.open_input(fpath) as fp:
        for line in fp:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(('#', '*')):
                header = stripped.lower()
                if 's-wave' in header or 'l=0' in header:
                    wave = 0
                elif 'p-wave' in header or 'l=1' in header:
                    wave = 1
                if 'd(bnl)' in header or 'd(ripl-3)' in header:
                    return 'ripl4', wave
                if 'ripl-3 average neutron resonance parameters' in header:
                    return 'ripl3', wave
                continue
            if _parse_int(line[:3]) is not None and line[4:6].strip().isalpha():
                return 'ripl3', wave
            if all(_parse_int(_slice(line, col)) is not None for col in (_COL_Z, _COL_N, _COL_A)):
                return 'ripl4', wave
    return ('ripl3' if legacy_name else 'ripl4'), wave


def read_ascii_file(fpath: str, *, default_wave=1) -> dict:
    """Read resonance data, retaining the last row per nuclide in the mapping."""
    layout, wave = _source_layout(fpath, default_wave)
    if layout == 'ripl3':
        records = _read_ripl3_records(fpath, wave)
    else:
        records = _read_ripl4_records(fpath)
    d = {}
    for n, packet in records:
        d[n] = packet
    return d


def _read_ripl3_file(fpath: str) -> dict:
    """Read the RIPL-3 fixed-width format as a one-row-per-nuclide mapping."""
    d = {}
    _, wave = _source_layout(fpath)
    for n, package in _read_ripl3_records(fpath, wave):
        d[n] = package
    return d


def _read_ripl3_records(fpath: str, wave: int) -> list:
    """Read every RIPL-3 row in file order, including duplicate nuclides."""
    records = []
    unreadable = 0
    with _db.open_input(fpath) as fp:
        for line in _db.table_lines(fp):
            if line.lstrip().startswith('#'):
                continue
            try:
                # The published Sn-117 p-wave row uses a decimal comma
                # in its strength field. Keep the fixed column positions.
                normalized = line[:46] + line[46:56].replace(',', '.') + line[56:]
                values = _db.read_fortran_record(_RIPL3_READER, normalized.rstrip('\n'))
                Z, sym, A, Io, Bn = values[:5]
                D, Derr, Str, Serr = values[5:9]
                # The table prints 0.00 for a strength function that is not
                # given. The RIPL-4 table leaves the same 34 entries blank.
                Str, Serr = Str or None, Serr or None
                # Some release records overflow the documented F4.1 gamma
                # fields (e.g. 1600. meV). Read those two fields as tokens at
                # their documented columns so their leading digits survive.
                gamma_fields = [None, None]
                gamma_starts = (58, 65)
                for match in _re.finditer(
                    r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?',
                    line[58:],
                ):
                    column = 58 + match.start()
                    nearest = min(range(2), key=lambda i: abs(gamma_starts[i] - column))
                    if abs(gamma_starts[nearest] - column) <= 3:
                        token = match.group()
                        value = float(token)
                        mantissa = _re.split('[Ee]', token, maxsplit=1)[0]
                        # F4.1 values with an explicit exponent and no decimal
                        # point use Fortran's implied one-place decimal.
                        if ('e' in token.lower()) and '.' not in mantissa:
                            value /= 10
                        gamma_fields[nearest] = value
                Gam, Gerr = gamma_fields
                tail = _re.search(r'\S+\s*$', line)
                reference = tail.group().strip() if tail and tail.start() >= 68 else None
                estimated_from_D1 = bool(reference and reference.startswith('*'))
                if estimated_from_D1:
                    reference = reference[1:] or None
                n = _c.Nuclide(Z=Z, A=A)
            except (ValueError, IndexError, TypeError):
                unreadable += 1
                continue
            # RIPL-3 D values are keV; radiative widths are meV.
            package = {
                'n': n, 'sym': sym, 'L': wave, 'Io': Io, 'parity': None,
                'Bn': Bn, 'D': D * 1000 if D is not None else None,
                'Derr': Derr * 1000 if Derr is not None else None,
                'Str': Str, 'Serr': Serr,
                'Gam': Gam / 1000 if Gam is not None else None,
                'Gerr': Gerr / 1000 if Gerr is not None else None,
                'reference': reference, 'estimated_from_D1': estimated_from_D1,
            }
            records.append((n, package))
    _db.warn_unreadable_rows(fpath, unreadable)
    return records


def _format_value(value, fmt_type, width, decimals=None):
    """Format a value for writing, handling None as blank spaces.

    Args:
        value: The value to format
        fmt_type: 'i' for integer, 'f' for float, 'e' for exponential, 'a' for string
        width: Total field width
        decimals: Number of decimal places (for float/exponential)
    """
    if value is None:
        return ' ' * width

    if fmt_type == 'i':
        return f"{int(value):>{width}d}"
    elif fmt_type == 'f':
        return f"{float(value):>{width}.{decimals}f}"
    elif fmt_type == 'e':
        return f"{float(value):>{width}.{decimals}E}"
    elif fmt_type == 'a':
        return f"{str(value):<{width}}"
    return str(value)


def write_ascii_file(fpath: str, data: dict) -> None:
    """Write resonance data to an ASCII file in the RIPL-4 format."""

    with _db.open_output(fpath) as fp:
        # Write header
        fp.write(FILE_HEADER)
        # Loop over data
        for n in data.keys():
            entries = data[n] if isinstance(data[n], (tuple, list)) else (data[n],)
            for entry in entries:

                sym = getattr(entry, 'sym', None) or entry.n.element_symbol
                parity = getattr(entry, 'parity', None) or ' '

                line_parts = [
                    _format_value(entry.n.Z, 'i', 4),       # Z (i4)
                    _format_value(entry.n.N, 'i', 4),       # N (i4)
                    _format_value(entry.n.A, 'i', 4),       # A (i4)
                    '  ',                                    # 2x
                    f"{sym:<2}",                            # Sym (a2)
                    '  ',                                    # 2x
                    _format_value(entry.L, 'i', 2),         # L (i2)
                    _format_value(entry.Io, 'f', 5, 1),     # J (f5.1)
                    ' ',                                     # 1x
                    f"{parity[:1]:<1}",                     # P (a1)
                    _format_value(entry.Bn, 'f', 10, 3),    # Sn (f10.3)
                    _format_value(entry.D,           'e', 12, 3),
                    _format_value(entry.Derr,        'e', 12, 3),
                    _format_value(entry.D_BNL,       'e', 12, 3),
                    _format_value(entry.D_BNL_err,   'e', 12, 3),
                    _format_value(entry.Gam,         'e', 12, 3),
                    _format_value(entry.Gerr,        'e', 12, 3),
                    _format_value(entry.Gam_BNL,     'e', 12, 3),
                    _format_value(entry.Gam_BNL_err, 'e', 12, 3),
                    _format_value(entry.Str,         'e', 12, 3),
                    _format_value(entry.Serr,        'e', 12, 3),
                    _format_value(entry.Str_BNL,     'e', 12, 3),
                    _format_value(entry.Str_BNL_err, 'e', 12, 3),
                ]
                fp.write(''.join(line_parts) + "\n")


def _ripl3_gamma_field(value):
    """Format legacy meV widths in the documented four-column field."""
    if value is None:
        return ' ' * 4
    meV = float(value) * 1000.0
    if abs(meV) < 100:
        field = f'{meV:4.1f}'
    elif abs(meV - round(meV)) < 1e-8 and abs(meV) < 1000:
        field = f'{int(round(meV)):3d}.'
    elif (abs(meV - round(meV)) < 1e-8
          and abs(meV / 100 - round(meV / 100)) < 1e-8
          and abs(meV) < 10000):
        field = f'{int(round(meV / 100)):2d}E3'
    elif abs(meV - round(meV)) < 1e-8 and abs(meV) < 10000:
        # Some published RIPL-3 fields already exceed F4.1 (e.g. 1310 meV).
        # Preserve the full integer token; the compatibility reader handles
        # this source convention even though strict Fortran F4.1 cannot.
        field = f'{int(round(meV)):4d}'
    else:
        field = ''
    if len(field) != 4:
        raise ValueError(
            f'RIPL-3 radiative width {meV:g} meV does not fit its F4.1 field.'
        )
    return field


def write_ripl3_ascii_file(fpath: str, data: dict, *, wave=1) -> None:
    """Write the legacy RIPL-3 resonance format, including source references."""
    waves = {
        entry.get('L') if isinstance(entry, dict) else entry.L
        for value in data.values()
        for entry in (value if isinstance(value, (tuple, list)) else (value,))
    } - {None}
    if len(waves) > 1 or not waves <= {0, 1}:
        raise ValueError('A RIPL-3 resonance file must contain a single s- or p-wave table.')
    wave = next(iter(waves), wave)
    with _db.open_output(fpath) as fp:
        fp.write(f'# RIPL-3 average neutron resonance parameters (L={wave})\n')
        for n, value in data.items():
            entries = value if isinstance(value, (tuple, list)) else (value,)
            for entry in entries:
                if isinstance(entry, dict):
                    entry = Entry(**entry)
                def field(value, width, fmt):
                    return ' ' * width if value is None else format(value, fmt)

                # RIPL-3 prints zeros for an s-wave strength function that is not given.
                Str, Serr = (0.0 if value is None and entry.L == 0 else value
                             for value in (entry.Str, entry.Serr))

                parts = [
                    f'{entry.n.Z:3d}', ' ', f'{(entry.sym or entry.n.element_symbol):<2}',
                    ' ', f'{entry.n.A:3d}', '  ', field(entry.Io, 3, '3.1f'),
                    '  ', field(entry.Bn, 6, '6.3f'), '  ',
                    field(None if entry.D is None else entry.D / 1000, 8, '8.2E'),
                    '  ', field(None if entry.Derr is None else entry.Derr / 1000, 8, '8.2E'),
                    '   ', field(Str, 4, '4.2f'), '  ',
                    field(Serr, 4, '4.2f'), '  ',
                ]
                prefix = ''.join(parts)
                if len(prefix) > 58:
                    raise ValueError('RIPL-3 resonance fields exceed column 58.')
                line = (
                    prefix.ljust(58) + _ripl3_gamma_field(entry.Gam) + '  '
                    + _ripl3_gamma_field(entry.Gerr) + '  '
                    + f'{("*" if entry.estimated_from_D1 else "") + (entry.reference or ""):>4}'
                )
                fp.write(line + '\n')


@_dataclass
class Entry(_db.NuclideDatabaseEntry):
    """An entry in the neutron resonance database.

    Contains s-wave or p-wave neutron resonance parameters from
    evaluated experimental data (RIPL-3 and BNL/Mughabghab 2018).

    The primary fields (``D``, ``Derr``, ``Gam``, ``Gerr``, ``Str``, ``Serr``)
    carry the RIPL-3 recommended values; the ``*_BNL`` fields carry the
    Mughabghab (2018) BNL evaluation.

    Attributes:
        n: Target nucleus (Nuclide object with Z, A, N properties)
        sym: Element symbol as it appears in the data file
        L: Angular momentum of the incident neutron (0 = s-wave, 1 = p-wave)
        Io: Spin of the target ground state
        parity: Parity of the target ground state ('+' or '-')
        Bn: Neutron binding energy for the compound nucleus [MeV]
        D: Average resonance spacing from RIPL-3 [eV]
        Derr: Uncertainty on D [eV]
        Gam: Average radiative width from RIPL-3 [eV]
        Gerr: Uncertainty on Gam [eV]
        Str: Neutron strength function from RIPL-3 [10^-4]
        Serr: Uncertainty on Str [10^-4]
        D_BNL: Average resonance spacing from BNL [eV]
        D_BNL_err: Uncertainty on D_BNL [eV]
        Gam_BNL: Average radiative width from BNL [eV]
        Gam_BNL_err: Uncertainty on Gam_BNL [eV]
        Str_BNL: Neutron strength function from BNL [10^-4]
        Str_BNL_err: Uncertainty on Str_BNL [10^-4]
        estimated_from_D1: RIPL-3 flag that D0 and its uncertainty were
            estimated from D1 (the source file's reference is prefixed by ``*``)
    """

    n           : _c.Nuclide = None
    sym         : str        = None
    L           : int        = None
    Io          : float      = None
    parity      : str        = None
    Bn          : float      = None
    D           : float      = None
    Derr        : float      = None
    Gam         : float      = None
    Gerr        : float      = None
    Str         : float      = None
    Serr        : float      = None
    reference   : str        = None
    estimated_from_D1: bool = False
    D_BNL       : float      = None
    D_BNL_err   : float      = None
    Gam_BNL     : float      = None
    Gam_BNL_err : float      = None
    Str_BNL     : float      = None
    Str_BNL_err : float      = None

    # Field descriptions for help/info display
    _field_info: _ClassVar[dict] = {
        'n':           'Target nucleus',
        'sym':         'Element symbol of target nucleus',
        'L':           'Angular momentum of incident neutron (0=s-wave, 1=p-wave)',
        'Io':          'Spin of the target ground state',
        'parity':      'Parity of the target ground state',
        'Bn':          'Neutron binding energy [MeV]',
        'D':           'Average resonance spacing (RIPL-3) [eV]',
        'Derr':        'Uncertainty on D (RIPL-3) [eV]',
        'Gam':         'Average radiative width (RIPL-3) [eV]',
        'Gerr':        'Uncertainty on Gam (RIPL-3) [eV]',
        'Str':         'Neutron strength function (RIPL-3) [10^-4]',
        'Serr':        'Uncertainty on Str (RIPL-3) [10^-4]',
        'reference':   'RIPL-3 source/reference key',
        'estimated_from_D1': 'RIPL-3 flag: D0 and its uncertainty were estimated from D1',
        'D_BNL':       'Average resonance spacing (BNL) [eV]',
        'D_BNL_err':   'Uncertainty on D_BNL [eV]',
        'Gam_BNL':     'Average radiative width (BNL) [eV]',
        'Gam_BNL_err': 'Uncertainty on Gam_BNL [eV]',
        'Str_BNL':     'Neutron strength function (BNL) [10^-4]',
        'Str_BNL_err': 'Uncertainty on Str_BNL [10^-4]',
    }

    @property
    def as_tuple(self) -> tuple:
        """Tuple representation matching the on-disk field order."""
        return (
            self.n.Z, self.n.N, self.n.A, self.n.element_symbol,
            self.L, self.Io, self.parity, self.Bn,
            self.D, self.Derr, self.D_BNL, self.D_BNL_err,
            self.Gam, self.Gerr, self.Gam_BNL, self.Gam_BNL_err,
            self.Str, self.Serr, self.Str_BNL, self.Str_BNL_err,
        )


class Database(_db.NuclideDatabase):

    reader: object = read_ascii_file
    entry : object = Entry
    writer: object = write_ascii_file
    _layout = None
    _wave = 1

    def __init__(self, data: dict = None) -> None:
        super().__init__()
        self.fits = {}
        if data:
            for n, entry in data.items():
                entries = entry if isinstance(entry, (tuple, list)) else (entry,)
                for item in entries:
                    obj = item if isinstance(item, Entry) else self.entry(**item)
                    self.fits.setdefault(n, []).append(obj)
                    self.data[n] = obj

    def load(self, fpath: str) -> None:
        layout, wave = _source_layout(fpath, self._wave)
        if layout == 'ripl3':
            packets = _read_ripl3_records(fpath, wave)
        else:
            packets = _read_ripl4_records(fpath)
        data = {}
        fits = {}
        for n, payload in packets:
            entry = self.entry(**payload)
            fits.setdefault(n, []).append(entry)
            data[n] = entry
        self.data = data
        self.fits = fits
        self._layout = layout
        self._wave = wave

    def get_fits(self, n) -> list:
        """Return every source record for ``n`` in file order."""
        n = self._key(n)
        if n not in self.fits:
            from riplpy.exceptions import NucleusNotFoundError
            raise NucleusNotFoundError(f'Nuclide {n!r} not found in database.')
        return list(self.fits[n])

    def filter(self, predicate=None, **kwargs):
        result = super().filter(predicate, **kwargs)
        result.fits = {n: list(self.fits[n]) for n in result.data if n in self.fits}
        result._layout, result._wave = self._layout, self._wave
        return result

    def filter_by_range(self, attr: str, min_val=None, max_val=None):
        result = super().filter_by_range(attr, min_val=min_val, max_val=max_val)
        result.fits = {n: list(self.fits[n]) for n in result.data if n in self.fits}
        result._layout, result._wave = self._layout, self._wave
        return result

    def save(self, fpath: str, *, format=None) -> None:
        """Preserve the loaded layout, or explicitly convert to ripl3/ripl4."""
        data = {n: self.fits.get(n) or entry for n, entry in self.data.items()}
        _save(fpath, data, type(self).writer, self._layout, self._wave, format)


def _save(fpath, data, writer, source_layout, wave, format):
    if format is None:
        legacy_name = _os.path.basename(fpath).lower() in ('resonances0.dat', 'resonances1.dat')
        format = source_layout or ('ripl3' if legacy_name else 'ripl4')
    if format == 'ripl3':
        write_ripl3_ascii_file(fpath, data, wave=wave)
    elif format == 'ripl4':
        writer(fpath, data)
    else:
        raise ValueError("Resonance output format must be 'ripl3' or 'ripl4'.")


# Create the local 'load' function with config, database object, and file_path_key pre-filled
load = _partial(_db.loader, config=_config, db_obj=Database, file_path_key=FILE_PATH_KEY)
