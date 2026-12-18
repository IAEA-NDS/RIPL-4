# -*- coding: utf-8 -*-
"""The base objects which define access to RIPL databases.

Python 3.10+ is expected to run this code properly.

"""

# OS
import errno as _errno
import io as _io
import os as _os
import shutil as _shutil
from hashlib import sha256 as _sha256

# CSV
import csv as _csv
import operator as _operator
import re as _re

# JSON
import json as _json
import warnings as _warnings
from math import isfinite as _isfinite

# Mapping and lock for tables read one element at a time
from collections.abc import MutableMapping as _MutableMapping
from contextlib import contextmanager as _contextmanager, suppress as _suppress
import contextvars as _contextvars
from numbers import Integral as _Integral, Real as _Real
from threading import RLock as _RLock
from uuid import uuid4 as _uuid4

# Dataclasses
from dataclasses import dataclass as _dataclass, fields as _fields, is_dataclass as _is_dataclass

# Typing
from typing import ClassVar as _ClassVar

# RIPLpy
from riplpy import _faithful, integrity as _integrity
from riplpy.collections import Element, NucleusBase, Nuclide as _Nuclide
from riplpy.exceptions import (
    DamagedFileWarning, NucleusNotFoundError, ElementNotFoundError, FileFormatError, RiplFileNotFoundError, RIPLPyError)

__all__ = ('DatabaseEntry', 'NuclideDatabaseEntry', 'PacketEntry', 'Database', 'NuclideDatabase', 'ElementDatabase', '_DbAccessor', 'load')


def read_number(text: str, kind: type = float):
    """Read one field of a fixed-width table. Text that is not a number raises ValueError.

    A blank field gives None, and so do NaN and the asterisks that Fortran prints
    for a number that does not fit. RIPL-4 has one of each among its dipole resonances.
    """
    text = text.strip()
    if not text.strip('*'):
        return None
    value = kind(text)
    return value if _isfinite(value) else None


def read_density_row(line: str, spins: int) -> list[float] | None:
    """Read one energy of a level-density table, or return None if any value is unreadable.

    A row holds U, T, NCUMUL, RHOOBS and RHOTOT and then one density per spin.
    """
    try:
        values = [float(token) for token in line.split()]
    except ValueError:
        return None
    return values if len(values) == 5 + spins else None


def table_lines(fp) -> list[str]:
    """Return the lines of a fixed-width table without blanks or a cut-off last row.

    An interrupted download or copy ends in the middle of a row. That row has no
    final newline and is as long as no other row. Its last number may be
    shortened, so it is left out with a warning.
    """
    lines = [line for line in fp if line.strip()]
    if len(lines) > 1 and not lines[-1].endswith('\n'):
        # Comments and column titles say nothing about the length of a row.
        lengths = {len(line.rstrip('\r\n')) for line in lines[:-1]
                   if not line.startswith('#') and not _re.search('[A-Za-z]{4}', line)}
        if lengths and len(lines[-1]) not in lengths:
            warn_unreadable_rows(fp.name, 1)
            lines.pop()
    return lines


# Files whose rows were not all read, with the state of the file at that time
_not_fully_read = {}


def _file_state(path: str) -> tuple:
    status = _os.stat(path)
    return status.st_ino, status.st_size, status.st_mtime_ns


def note_left_out(fpath: str) -> None:
    """Remember that data of this file were left out, so that a save cannot delete them."""
    path = _os.path.realpath(fpath)
    with _suppress(OSError):
        _not_fully_read[path] = _file_state(path)


def open_input(fpath: str):
    """Open a data file for reading, and warn if it is not as it was published or saved.

    A missing row or a file cut after a row cannot be seen in the table itself.
    """
    with open(fpath, 'rb') as fp:
        data = fp.read()
    _integrity.warn_if_damaged(fpath, data)
    stream = _io.BytesIO(data)
    stream.name = str(fpath)
    return _io.TextIOWrapper(stream, encoding='utf-8', errors='replace')


def warn_missing_files(folder: str) -> None:
    """Warn if files of a published folder of tables are not there."""
    try:
        missing = _integrity.missing_files(folder, _os.listdir(folder))
    except OSError:
        return
    if missing:
        listed = ', '.join(missing[:10]) + (', ...' if len(missing) > 10 else '')
        _integrity.warn(f"{len(missing)} file{'s' if len(missing) > 1 else ''} of RIPL "
                        f"{'are' if len(missing) > 1 else 'is'} missing in {folder}: {listed}")


def warn_if_published_missing(fpath: str) -> bool:
    """Warn if ``fpath`` is a file that RIPL publishes in its folder, and say whether it is.

    A reader that is asked for one element finds no file. Without the warning that
    would look like an element that RIPL has no data for.
    """
    folder, name = _os.path.split(fpath)
    try:
        missing = _integrity.missing_files(folder, _os.listdir(folder))
    except OSError:
        return False
    if name in missing:
        _integrity.warn(f"{fpath} is missing. RIPL publishes it, so its data are missing. Copy it again from "
                        "the RIPL original.")
    return name in missing


class _ChecksumWriter(_io.RawIOBase):
    """Pass bytes on to a file and keep the checksum of all of them."""

    def __init__(self, fp):
        self._fp, self.checksum = fp, _sha256()

    def writable(self):
        return True

    def fileno(self):
        return self._fp.fileno()

    def write(self, data):
        if not self._fp.closed:  # Text left after an error is dropped with the file.
            self.checksum.update(data)
            self._fp.write(data)
        return len(data)


def _replace_text(target: str, text: str) -> None:
    """Replace a small text file in one step."""
    temporary = f'{target}.{_uuid4().hex}.tmp'
    try:
        with open(temporary, 'x', encoding='utf-8', newline='\n') as fp:
            fp.write(text)
            fp.flush()
            _os.fsync(fp.fileno())
        _os.replace(temporary, target)
    except BaseException:
        with _suppress(FileNotFoundError):
            _os.unlink(temporary)
        raise


def _sha256_of(fpath: str) -> str:
    checksum = _sha256()
    with open(fpath, 'rb') as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


# Paths whose text is kept in memory instead of written, while RIPLpy compares
# two layouts of a table. Each holds the bytes written to it, or None.
_in_memory = _contextvars.ContextVar('riplpy_in_memory', default=None)


@_contextmanager
def _written_to_memory(fpath: str):
    """Keep what is written to ``fpath`` through open_output in memory, and return it as a dict entry."""
    target = _os.path.realpath(fpath)
    kept = {target: None}
    token = _in_memory.set(kept)
    try:
        yield kept
    finally:
        _in_memory.reset(token)


@_contextmanager
def open_output(fpath: str, newline: str | None = None, checksum: bool = True):
    """Open a text file for writing without putting an existing file at risk.

    The text goes to a temporary file in the same folder, which is read back and
    compared. It takes the place of an existing file only after all of it has
    reached the disk. If an entry cannot be written, the disk is full or the program
    is interrupted, the existing file stays as it was.

    A file with rows that were left out when it was read is not replaced, because
    those rows would be lost. Neither is a file that is not as it was published or
    saved, because rows may be missing in the table that was read from it.

    The checksum of the new file is written to ``<fpath>.sha256``, which later shows
    if the file was damaged. With ``checksum=False`` this is only done if there is
    such a file already.
    """
    target = _os.path.realpath(fpath)
    kept = _in_memory.get()
    if kept is not None and target in kept:
        buffer = _io.BytesIO()
        fp = _io.TextIOWrapper(buffer, encoding='utf-8', newline=newline)
        yield fp
        fp.flush()
        kept[target] = buffer.getvalue()
        return
    existing = _os.path.exists(target)
    if existing and not _os.path.isfile(target):
        # A device such as /dev/stdout holds no data. A folder raises an error here.
        with open(fpath, 'w', encoding='utf-8', newline=newline) as fp:
            yield fp
        return
    if existing and not _os.access(target, _os.W_OK):
        raise PermissionError(_errno.EACCES, _os.strerror(_errno.EACCES), str(fpath))
    if existing and _not_fully_read.get(target) == _file_state(target):
        raise RIPLPyError(f"{fpath} has rows that could not be read. Writing over the file would delete them. "
                          "Save under another name, or repair the file and load it again.")
    if existing:
        status, message = _integrity.check(target, label=str(fpath))
        if status == 'changed':
            raise RIPLPyError(f"{message} Writing over it could delete data. Save under another name, or move the "
                              "file away first.")
    if not _os.path.isdir(_os.path.dirname(target)):
        raise FileNotFoundError(_errno.ENOENT, _os.strerror(_errno.ENOENT), str(fpath))

    name, listing = _os.path.basename(target), target + _integrity.SUFFIX
    had_listing = _os.path.exists(listing)
    temporary = f'{target}.{_uuid4().hex}.tmp'
    try:
        with open(temporary, 'xb') as raw:
            writer = _ChecksumWriter(raw)
            fp = _io.TextIOWrapper(writer, encoding='utf-8', newline=newline)
            yield fp
            fp.flush()
            raw.flush()
            _os.fsync(raw.fileno())
        digest = writer.checksum.hexdigest()
        if _sha256_of(temporary) != digest:
            raise OSError(_errno.EIO, 'The file on the disk differs from what was written', str(fpath))
        if existing:
            _shutil.copymode(target, temporary)
        record = f'{digest}  {name}\n'
        if checksum or had_listing:
            # The table and its checksum cannot be replaced in one step. Until the
            # table is replaced, the old one is listed as well.
            _replace_text(listing, record + (f'{_sha256_of(target)}  {name}\n' if existing else ''))
        try:
            _os.replace(temporary, target)
        except Exception:
            if not had_listing:
                with _suppress(OSError):
                    _os.unlink(listing)
            raise
        if existing and (checksum or had_listing):
            with _suppress(OSError):
                _replace_text(listing, record)
    except BaseException:
        with _suppress(FileNotFoundError):
            _os.unlink(temporary)
        raise


def warn_unreadable_rows(fpath: str, count: int) -> None:
    """Warn that ``count`` rows of a data file were left out."""
    if count:
        note_left_out(fpath)
        _warnings.warn(f"{count} row{'s' if count > 1 else ''} of {fpath} could not be read and "
                       "are left out. Compare the file with the RIPL original.", DamagedFileWarning, stacklevel=2)


def warn_unreadable_file(fpath: str, error: Exception) -> None:
    """Warn that a data file was left out."""
    note_left_out(fpath)
    _warnings.warn(f"{fpath} could not be read and is left out: {error}", DamagedFileWarning, stacklevel=2)


def warn_cut_text(fpath: str, lines: list[str]) -> None:
    """Warn that a file with free text, where no row length is known, was cut off."""
    if lines and not lines[-1].endswith('\n'):
        note_left_out(fpath)
        _warnings.warn(f"{fpath} ends inside a line, so it may be incomplete", DamagedFileWarning, stacklevel=3)


def table_symbol(nucleus) -> str:
    """Return the symbol as RIPL tables print it in a two-character column.

    One-letter symbols are followed by a space, and the neutron is ``n``.
    Elements beyond oganesson have three-letter systematic symbols. RIPL prints
    the last two digits of the atomic number instead, for example 19 for 119.
    """
    if nucleus.Z == 0:
        return 'n '
    symbol = nucleus.element_symbol
    return f'{symbol:<2}' if len(symbol) <= 2 else f'{nucleus.Z % 100:02d}'


class _NotFast(Exception):
    """A value or format that the fast formatter leaves to ``fortranformat``."""


def _fast_steps(writer):
    """Return the fields of a Fortran format as simple steps, or None if one is not simple.

    The steps are cached on the writer. Simple are X, I, A, F without a scale factor
    and E with a scale factor of 0 or 1, as RIPL formats use them.
    """
    steps = getattr(writer, '_riplpy_steps', 0)
    if steps != 0:
        return steps
    try:
        from importlib.metadata import version
        from fortranformat._misc import expand_edit_descriptors
        # The fast formatter writes what version 2 writes. Version 1 writes some
        # numbers otherwise, such as a small negative number rounded to zero.
        descriptors = expand_edit_descriptors(writer._eds) if version('fortranformat').split('.')[0] == '2' else None
    except Exception:  # noqa: BLE001 - fortranformat then writes every record itself, as before.
        descriptors = None
    steps, scale = ([], 0) if descriptors else (None, 0)
    for ed in descriptors or ():
        name = type(ed).__name__  # Version 1 has no ``name`` attribute.
        if name in ('X', 'TR'):
            steps.append(('X', ed.num_chars))
        elif name == 'P':
            scale = ed.scale
        elif name == 'I' and ed.min_digits is None and ed.width:
            steps.append(('I', ed.width))
        elif name == 'A':
            steps.append(('A', ed.width))
        elif name == 'F' and scale == 0 and ed.width and ed.decimal_places:
            steps.append(('F', ed.width, ed.decimal_places))
        elif name == 'E' and scale in (0, 1) and ed.exponent is None and ed.width and ed.decimal_places:
            steps.append(('E', ed.width, ed.decimal_places, scale))
        else:
            steps = None
            break
    writer._riplpy_steps = steps
    return steps


# A record the template below cannot be trusted with: a value that is not a
# number, a power of ten with three digits, or a negative zero, which
# fortranformat writes without its sign.
_SUSPECT = _re.compile(r'nan|inf|NAN|INF|E[+-][0-9]{3}|-0\.0+(?![0-9])')
_TIE = _re.compile(r'500[|e]')
_PLAIN = frozenset((int, float, str))


def _template(writer):
    """Return a printf template that writes a whole record of a Fortran format, or None.

    Returns (template, length of a record, template of the digits after the
    last place of each real field, the getter of those fields, number of
    values). It is cached on the writer.
    """
    compiled = getattr(writer, '_riplpy_template', 0)
    if compiled != 0:
        return compiled
    steps, compiled = _fast_steps(writer), None
    if steps:
        parts, extra, reals, length, spaces, count = [], [], [], 0, 0, 0
        for step in steps:
            kind = step[0]
            if kind == 'X':
                spaces += step[1]
                continue
            width = step[1]
            if kind == 'A' and width is None or kind == 'F' and width > 16 or kind == 'E' and step[3] != 1:
                break
            parts.append(' ' * spaces)
            length += spaces + width
            spaces = 0
            if kind == 'I':
                parts.append(f'%{width}d')
            elif kind == 'A':
                parts.append(f'%{width}.{width}s')
            else:
                places = step[2]
                parts.append(f'%{width}.{places}' + ('f' if kind == 'F' else 'E'))
                extra.append(f'%.{places + 3}' + ('f|' if kind == 'F' else 'e|'))
                reals.append(count)
            count += 1
        else:
            if len(reals) == 1:
                index = reals[0]
                getter = lambda values: (values[index],)  # noqa: E731
            else:
                getter = _operator.itemgetter(*reals) if reals else None
            compiled = (''.join(parts), length, ''.join(extra), getter, count)
    writer._riplpy_template = compiled
    return compiled


def _from_template(writer, values: tuple) -> str | None:
    """Return the record written in one step from its template, or None if that cannot be trusted."""
    compiled = _template(writer)
    if compiled is None:
        return None
    template, length, extra, getter, count = compiled
    if len(values) != count or not _PLAIN.issuperset(map(type, values)):
        return None
    try:
        text = template % values
    except (TypeError, ValueError, OverflowError):
        return None
    if len(text) != length or _SUSPECT.search(text):
        return None  # A field too narrow for its value, or a value to look at closely
    if getter is not None and _TIE.search(extra % getter(values)):
        return None  # A value near a half of its last place, where the two roundings can differ
    return text


def _real(value):
    """Return the sign and the absolute value of a finite real number, as fortranformat sees them."""
    kind = type(value)
    if (kind is not float and kind is not int) and (isinstance(value, bool) or not isinstance(value, _Real)):
        raise _NotFast
    if not _isfinite(value):
        raise _NotFast
    return ('-' if value < 0 else ''), abs(value)


def _digits(size):
    """Return the 38 significant digits fortranformat starts from, as an integer, and the power of ten of the first."""
    text = f'{size:.37e}'
    return int(text[0] + text[2:39]), int(text[40:])


def _half_up(number: int, places: int) -> int:
    """Divide by 10**places, rounding a half up, as fortranformat rounds its digits."""
    if places <= 0:
        return number * 10 ** -places
    quotient, remainder = divmod(number, 10 ** places)
    return quotient + (2 * remainder >= 10 ** places)


def _near_half(size, places: int, kind: str) -> bool:
    """Tell whether a number is so near a half of its last place that rounding it twice can differ.

    fortranformat rounds the number to 38 digits first, and then a half up.
    Python rounds it once, exactly. The two agree unless the three digits after
    the last place are 500, or the number is too large for 38 digits to hold.
    """
    extra = f'%.{places + 3}{kind}' % size
    at = places + 2 if kind == 'e' else len(extra) - 3
    return extra[at:at + 3] == '500' or size >= 1e15


def _fast_f(width, places, value) -> str:
    """Format Fw.d as fortranformat does: 38 digits, then rounding half up."""
    sign, size = _real(value)
    if size == 0:
        sign, text = '', f'%.{places}f' % 0.0
    elif not _near_half(size, places, 'f'):
        text = f'%.{places}f' % size
    else:
        digits, power = _digits(size)
        whole, part = divmod(_half_up(digits, 37 - power - places), 10 ** places)
        text = f'{whole}.{part:0{places}d}'
    if text[0] == '0' and len(sign) + len(text) > width:
        text = text[1:]  # The zero before the point is left out if the field has no room for it.
    text = sign + text
    return '*' * width if len(text) > width else text.rjust(width)


def _exponent(power: int) -> str | None:
    if abs(power) > 999:
        return None
    return f'{power:+04d}' if abs(power) > 99 else f'E{power:+03d}'


def _fast_e(width, places, scale, value) -> str:
    """Format Ew.d, or 1PEw.d, as fortranformat does."""
    sign, size = _real(value)
    if size == 0:
        sign, power = '', 0
        mantissa = ('0.' if scale else '.') + '0' * places
    elif scale == 0:
        digits, power = f'{size:.{places - 1}e}'.split('e')
        mantissa, power = '.' + digits.replace('.', ''), int(power) + 1
    elif not _near_half(size, places, 'e'):
        text = f'%.{places}E' % size  # As d.dddE+xx, which is 1PE when the power has two digits
        if len(text) == places + 6:
            text = sign + text
            return '*' * width if len(text) > width else text.rjust(width)
        mantissa, power = text[:places + 2], int(text[places + 3:])
    else:
        digits, power = _digits(size)
        number = _half_up(digits, 37 - places)
        if number >= 10 ** (places + 1):
            number, power = number // 10, power + 1  # Rounded up to the next power of ten
        whole, part = divmod(number, 10 ** places)
        mantissa = f'{whole}.{part:0{places}d}'
    exponent = _exponent(power)
    if exponent is None:
        return '*' * width
    if scale == 0 and len(sign) + 1 + len(mantissa) + len(exponent) <= width:
        mantissa = '0' + mantissa
    text = sign + mantissa + exponent
    return '*' * width if len(text) > width else text.rjust(width)


def _fast_record(steps, values, blank_none: bool) -> str:
    out, length, position, index = [], 0, 0, 0
    for step in steps:
        kind = step[0]
        if kind == 'X':
            position += step[1]
            continue
        if index >= len(values):
            break
        value = values[index]
        index += 1
        width = step[1]
        if value is None and (blank_none or kind == 'A'):
            field = ' ' * (width or 0)
        elif kind == 'I':
            if value is None:
                value = 0
            elif type(value) is not int and (isinstance(value, bool) or not isinstance(value, _Real)
                                             or not _isfinite(value)):
                raise _NotFast
            number = int(value)
            field = str(number)
            field = '*' * width if len(field) > width else field.rjust(width)
        elif kind == 'A':
            field = str(value)
            if width is not None:
                field = field.rjust(width) if width >= len(field) else field[:width]
        elif kind == 'F':
            field = _fast_f(width, step[2], 0.0 if value is None else value)
        else:
            field = _fast_e(width, step[2], step[3], 0.0 if value is None else value)
        if position > length:
            out.append(' ' * (position - length))
        out.append(field)
        position = length = position + len(field)
    if index < len(values):
        raise _NotFast  # The format would be used again for the remaining values.
    return ''.join(out)


def write_fortran_record(writer, values) -> str:
    """Format a record without converting missing numeric values to zero.

    ``fortranformat`` treats ``None`` as numeric zero. RIPL readers interpret
    blank numeric fields as missing, so preserve that distinction by blanking
    the corresponding formatted field while retaining the record layout.
    """
    values = tuple(values)
    text = _from_template(writer, values)
    if text is not None:
        return text
    steps = _fast_steps(writer)
    if steps:
        try:
            return _fast_record(steps, values, blank_none=True)
        except _NotFast:
            pass
    return _blank_missing(writer, values)


def _blank_missing(writer, values: tuple) -> str:
    """Format a record with fortranformat, and blank the fields of missing values."""
    line = writer.write(values)
    descriptors = getattr(writer, '_eds', None)
    if not descriptors or not any(value is None for value in values):
        return line

    numeric = {'I', 'F', 'E', 'D', 'G', 'L'}
    position = 0
    value_index = 0
    for descriptor in descriptors:
        kind = type(descriptor).__name__
        if kind == 'X':
            position += descriptor.num_chars
            continue
        width = getattr(descriptor, 'width', None)
        if width is None or kind not in numeric | {'A'}:
            # Scale factors and other non-field controls consume no value.
            continue
        repeat = getattr(descriptor, 'repeat', None) or 1
        for _ in range(repeat):
            if value_index >= len(values):
                break
            if values[value_index] is None and kind in numeric:
                line = line[:position] + (' ' * width) + line[position + width:]
            position += width
            value_index += 1
    return line


# Columns of each Fortran format read so far: (kind, start, end, scale factor).
_FIELD_COLUMNS = {}


def _field_columns(reader) -> list | None:
    """Return the columns of a format, or None if it is not a plain list of fields."""
    if reader.format not in _FIELD_COLUMNS:
        columns, position, scale = [], 0, 0
        for descriptor in getattr(reader, '_eds', None) or ():
            kind = type(descriptor).__name__
            if kind == 'X':
                position += descriptor.num_chars
            elif kind == 'P':
                scale = descriptor.scale
            elif kind in ('A', 'I', 'F', 'E', 'D') and descriptor.width:
                for _ in range(descriptor.repeat or 1):
                    columns.append((kind, position, position + descriptor.width, scale))
                    position += descriptor.width
            else:
                columns = None
                break
        _FIELD_COLUMNS[reader.format] = columns or None
    return _FIELD_COLUMNS[reader.format]


def _read_plain_record(columns, line) -> list | None:
    """Read a record by slicing it, or return None if a field needs Fortran's rules.

    Those rules cover implied decimal points, blanks inside a number, exponents
    without a letter and scale factors.
    """
    parts = line.splitlines()
    if len(parts) != 1:
        return None
    record, values = parts[0], []
    for kind, start, end, scale in columns:
        field = record[start:end]
        if kind == 'A':
            values.append(field.ljust(end - start))
            continue
        field = field.strip(' ')
        if not field.strip('-'):
            values.append(None)
            continue
        if kind != 'I' and ('.' not in field or (scale and 'E' not in field)):
            return None
        try:
            values.append(int(field) if kind == 'I' else float(field))
        except ValueError:
            return None
    return values


def read_fortran_record(reader, line) -> list:
    """Read a record while distinguishing unreported numeric fields from zeroes.

    A blank field and a field holding only dashes both mean that the source
    reports no value. ``fortranformat`` returns zero for either. It is also slow,
    so it only reads the records that need it.
    """
    columns = _field_columns(reader)
    values = _read_plain_record(columns, line) if columns else None
    return _read_any_record(reader, line) if values is None else values


def _read_any_record(reader, line) -> list:
    """Read a record with ``fortranformat``, with None for unreported numbers."""
    values = reader.read(line)
    descriptors = getattr(reader, '_eds', None)
    if not descriptors:
        return values

    numeric = {'I', 'F', 'E', 'D', 'G', 'L'}
    position = 0
    value_index = 0
    for descriptor in descriptors:
        kind = type(descriptor).__name__
        if kind == 'X':
            position += descriptor.num_chars
            continue
        width = getattr(descriptor, 'width', None)
        if width is None or kind not in numeric | {'A'}:
            continue
        repeat = getattr(descriptor, 'repeat', None) or 1
        for _ in range(repeat):
            if value_index >= len(values):
                break
            field = line[position:position + width]
            if kind in numeric and not field.strip().strip('-'):
                values[value_index] = None
            position += width
            value_index += 1
    return values

@_dataclass
class DatabaseEntry:
    """A generic database entry. This class is expected to be extended. """

    # Class-level metadata for field descriptions (override in subclasses)
    # Format: {'field_name': 'description with [units]'}
    _field_info: _ClassVar[dict] = {}

    @property
    def as_list(self, ) -> list:
        """Return a list representation of the object. """
        return [getattr(self, f.name) for f in _fields(self.__class__)]

    @property
    def as_tuple(self, ) -> tuple:
        """Return a tuple representation of the object. Intended for writing to file. """
        return tuple(self.as_list)

    @property
    def as_dict(self, ) -> dict:
        """Return a dictionary representation of the object. Useful packaging for other objects. """
        d = {}
        for f in _fields(self.__class__):
            d[f.name] = getattr(self, f.name)
        return d

    def __repr__(self) -> str:
        """Return a pretty string representation of the entry."""
        class_name = type(self).__name__
        field_strs = []
        for f in _fields(self.__class__):
            value = getattr(self, f.name)
            # Format based on type
            if isinstance(value, float):
                field_strs.append(f"{f.name}={value:.4g}")
            elif isinstance(value, str) and len(value) > 20:
                field_strs.append(f"{f.name}='{value[:17]}...'")
            elif hasattr(value, 'Z') and hasattr(value, 'A'):
                # Nucleus-like object
                field_strs.append(f"{f.name}={value.element_symbol}-{value.A}")
            else:
                field_strs.append(f"{f.name}={value!r}")
        return f"{class_name}({', '.join(field_strs)})"

    def summary(self) -> str:
        """Return a formatted summary of the entry with field descriptions."""
        lines = [f"Entry: {type(self).__name__}"]
        lines.append("-" * 40)

        # Get field info if available
        field_info = getattr(type(self), '_field_info', None) or {}

        for f in _fields(self.__class__):
            value = getattr(self, f.name)
            desc = field_info.get(f.name, '')

            # Format value
            if isinstance(value, float):
                val_str = f"{value:.6g}"
            elif hasattr(value, 'Z') and hasattr(value, 'A'):
                val_str = f"{value.element_symbol}-{value.A} (Z={value.Z}, N={value.N})"
            else:
                val_str = repr(value)

            # Build line
            if desc:
                lines.append(f"  {f.name}: {val_str}")
                lines.append(f"       {desc}")
            else:
                lines.append(f"  {f.name}: {val_str}")

        return "\n".join(lines)

    @classmethod
    def fields(cls) -> list:
        """Return list of field names for this entry type."""
        return [f.name for f in _fields(cls)]

    @classmethod
    def field_info(cls) -> dict:
        """Return field information including types and descriptions."""
        info = {}
        field_descriptions = getattr(cls, '_field_info', None) or {}

        for f in _fields(cls):
            info[f.name] = {
                'type': str(f.type) if f.type else 'Any',
                'description': field_descriptions.get(f.name, ''),
            }
        return info


@_dataclass
class NuclideDatabaseEntry(DatabaseEntry):

    @property
    def as_tuple(self, ) -> tuple:
        """Return a tuple representation of the object. Intended for writing to file. """
        lst = [self.n.Z, self.n.A, table_symbol(self.n)]
        for f in _fields(self.__class__):
            if f.name != 'n':
                lst.append(getattr(self, f.name))
        return tuple(lst)


class PacketEntry:
    """A uniform, dict-backed database entry for array/spectral datasets.

    The scalar RIPL sections use frozen ``@dataclass`` entries. The large
    RIPL-4 array/spectral products (gamma D1M/SMLO/TLO/GSF, the combinatorial
    level densities, fission paths, …) are naturally variable-width tables and
    were historically stored as bare ``dict`` packets. ``PacketEntry`` wraps
    such a packet so that *every* database — scalar or spectral — yields an
    entry exposing the same interface (``.as_dict``/``.as_list``/``.fields()``/
    ``.field_info()``/``.summary()`` and ``__repr__``) used by the export
    machinery (``to_dataframe``/``to_json``/``to_csv``).

    Both attribute access (``entry.U``) and item access (``entry['U']``) work,
    so existing code and documentation that treated packets as plain dicts
    keeps working unchanged.

    Subclasses may set ``_field_info`` (``{name: 'description [units]'}``) for
    schema/units documentation, exactly like the dataclass entries.
    """

    _field_info: _ClassVar[dict] = {}

    def __init__(self, packet: dict | None = None, **kwargs) -> None:
        data = dict(packet) if packet else {}
        data.update(kwargs)
        # Store under a private name so attribute access cannot shadow it.
        object.__setattr__(self, '_data', data)

    # -- mapping-style access (backwards compatible with the old dict packets)
    def __getitem__(self, key):
        return self._data[key]

    def __setitem__(self, key, value):
        self._data[key] = value

    def __setattr__(self, name, value):
        """Keep attribute updates synchronized with existing packet fields."""
        data = self.__dict__.get('_data')
        if data is not None and name in data and not hasattr(type(self), name):
            data[name] = value
            return
        object.__setattr__(self, name, value)

    def __contains__(self, key) -> bool:
        return key in self._data

    def get(self, key, default=None):
        return self._data.get(key, default)

    def keys(self):
        return self._data.keys()

    def values(self):
        return self._data.values()

    def items(self):
        return self._data.items()

    def __iter__(self):
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    # -- attribute-style access
    def __getattr__(self, name):
        # __getattr__ is only called when normal lookup fails, so _data is safe.
        try:
            return self._data[name]
        except KeyError as exc:
            raise AttributeError(name) from exc

    # -- uniform Entry interface (parallels DatabaseEntry)
    @property
    def as_dict(self) -> dict:
        """Return the underlying packet as a plain dictionary."""
        return dict(self._data)

    @property
    def as_list(self) -> list:
        """Return the packet values in key order."""
        return list(self._data.values())

    @property
    def as_tuple(self) -> tuple:
        """Return the packet values in key order as a tuple."""
        return tuple(self._data.values())

    def fields(self) -> list:
        """Return the packet's field names."""
        return list(self._data.keys())

    def field_info(self) -> dict:
        """Return field information (type + description) for this entry."""
        info = {}
        descriptions = getattr(type(self), '_field_info', None) or {}
        for name, value in self._data.items():
            info[name] = {
                'type': type(value).__name__,
                'description': descriptions.get(name, ''),
            }
        return info

    def summary(self) -> str:
        """Return a formatted summary of the entry with field descriptions."""
        lines = [f"Entry: {type(self).__name__}", "-" * 40]
        descriptions = getattr(type(self), '_field_info', None) or {}
        for name, value in self._data.items():
            if isinstance(value, (list, tuple)):
                val_str = f"<{type(value).__name__} of {len(value)}>"
            elif hasattr(value, 'Z') and hasattr(value, 'A'):
                val_str = f"{value.element_symbol}-{value.A} (Z={value.Z}, N={value.N})"
            elif isinstance(value, float):
                val_str = f"{value:.6g}"
            else:
                val_str = repr(value)
            desc = descriptions.get(name, '')
            lines.append(f"  {name}: {val_str}")
            if desc:
                lines.append(f"       {desc}")
        return "\n".join(lines)

    def __repr__(self) -> str:
        parts = []
        for name, value in self._data.items():
            if isinstance(value, (list, tuple)):
                parts.append(f"{name}=<{type(value).__name__} of {len(value)}>")
            elif hasattr(value, 'Z') and hasattr(value, 'A'):
                parts.append(f"{name}={value.element_symbol}-{value.A}")
            elif isinstance(value, float):
                parts.append(f"{name}={value:.4g}")
            else:
                parts.append(f"{name}={value!r}")
        return f"{type(self).__name__}({', '.join(parts)})"


_READ_LOCK = _RLock()


def _element_of_file(fpath: str) -> int | None:
    """Return the atomic number in a file name such as ``z026.dat``, or None."""
    name = _re.fullmatch(r'z(\d+)\.\w+', _os.path.basename(fpath))
    return int(name[1]) if name else None


def check_element_file(fpath: str, nuclides) -> None:
    """Raise ValueError if ``fpath`` is the file of one element and others would go into it.

    Such a file would be read as that element only, next to the files of the others.
    """
    Z = _element_of_file(fpath)
    others = sorted({n.Z for n in nuclides} - {Z})
    if Z is not None and others:
        raise ValueError(
            f"{_os.path.basename(fpath)} is the name of the file for Z = {Z}, but the table has nuclides with "
            f"Z = {', '.join(map(str, others[:5]))}{', ...' if len(others) > 5 else ''}. "
            f"Save filter(Z={Z}) to it, or save the whole table under another name.")


class ElementFiles(_MutableMapping):
    """Entries of a table stored in one file per element, read when first used.

    Behaves like the dictionary it replaces. A lookup reads the file of that
    element, and anything that needs every entry reads the remaining files.

    Args:
        db_class: Database class whose ``load()`` reads one of the files. If it
            has a ``nuclides_in()``, the nuclides are listed without a full read.
        files: Path of the file of each element, keyed by atomic number.
    """

    def __init__(self, db_class, files: dict) -> None:
        self._db_class = db_class
        self._unread = {Z: _os.path.abspath(files[Z]) for Z in sorted(files)}
        self._elements = dict.fromkeys(self._unread)
        self._listed = {}

    def element(self, Z: int) -> dict:
        """Return the entries of one element, reading its file if necessary."""
        if Z in self._unread:
            with _READ_LOCK:
                if Z in self._unread:
                    db = self._db_class()
                    try:
                        db.load(self._unread[Z])
                    except Exception as exc:
                        raise FileFormatError(f"Failed to read {self._unread[Z]}: {exc}") from exc
                    own = self._own(Z, db.data, self._unread[Z])
                    self._elements[Z] = {n: db.data[n] for n in own}
                    del self._unread[Z]
        return self._elements.get(Z) or {}

    @staticmethod
    def _own(Z, nuclides, path) -> list:
        """Return the nuclides of element ``Z``. A file has no others unless it was overwritten."""
        own = [n for n in nuclides if n.Z == Z]
        if len(own) < len(nuclides):
            note_left_out(path)
            _warnings.warn(f"{path} has nuclides of other elements than Z = {Z}. They are left out. Compare the "
                           "file with the RIPL original, or load it by itself to get them.", DamagedFileWarning, stacklevel=2)
        return own

    def items_of(self, wanted):
        """Iterate over the entries of the elements for which ``wanted(Z)`` is true."""
        for Z in [Z for Z in self._elements if wanted(Z)]:
            yield from self.element(Z).items()

    def _keys_of(self, Z):
        """List the keys of one element, from the headings of its file if it is unread."""
        list_nuclides = getattr(self._db_class, 'nuclides_in', None)
        path = self._unread.get(Z)
        if path is None or list_nuclides is None:
            return self.element(Z)
        if Z not in self._listed:
            self._listed[Z] = self._own(Z, list_nuclides(path), path)
        return self._listed[Z]

    def __getitem__(self, key):
        return self.element(getattr(key, 'Z', None))[key]

    def __contains__(self, key) -> bool:
        return key in self.element(getattr(key, 'Z', None))

    def __setitem__(self, key, value) -> None:
        Z = getattr(key, 'Z', None)
        self.element(Z)
        self._elements.setdefault(Z, {})[key] = value

    def __delitem__(self, key) -> None:
        del self.element(getattr(key, 'Z', None))[key]

    def __iter__(self):
        for Z in list(self._elements):
            yield from self._keys_of(Z)

    def __len__(self) -> int:
        return sum(len(self._keys_of(Z)) for Z in self._elements)

    def __bool__(self) -> bool:
        return bool(self._unread) or any(self._elements.values())

    def clear(self) -> None:
        self._unread, self._elements, self._listed = {}, {}, {}

    def copy(self) -> dict:
        return dict(self)

    def __repr__(self) -> str:
        return f"<{len(self._elements)} element files, {len(self._elements) - len(self._unread)} read>"


class Database:
    """A generic representation of a RIPL database that accesses information from a single ASCII file. 
    
       More complicated databases may have multiple reader and writer methods.
    """

    reader: object = None # The method to read data from a specified ASCII file
    entry : object = None # The object which represents an entry in the database
    writer: object = None # The method to write data to a specified ASCII file

    def __init__(self, data: dict | None = None) -> None:
        """Initialize the object. """
        self.data = data if data is not None else {}

    def __init_subclass__(cls, **kwargs):
        """Make load() remember its file, and save() keep that file's layout (see riplpy._faithful)."""
        super().__init_subclass__(**kwargs)
        for name, wrap, mark in (('load', _faithful.remember_source, '_remembers_source'),
                                 ('save', _faithful.keep_layout, '_keeps_layout')):
            method = cls.__dict__.get(name)
            if callable(method) and not getattr(method, mark, False):
                setattr(cls, name, wrap(method))

    def capabilities(self) -> dict:
        """Describe read/write support exposed by this database class."""
        cls = type(self)
        writer = getattr(cls, 'writer', None)
        save_override = getattr(cls, 'save', Database.save) is not Database.save
        return {
            'readable': getattr(cls, 'reader', None) is not None,
            'writable': writer is not None or save_override,
            'reader': getattr(cls, 'reader', None) is not None,
            'writer': writer is not None or save_override,
            'iter_entries': True,
            'iter_records': True,
        }

    def schema(self) -> dict:
        """Return structured metadata about the entry and sampled key types.

        Type and shape values for packet entries are inferred from the first
        record. They describe the observed entry, not a guarantee that every
        row has an identical shape.
        """
        entry_name = None
        if self.entry is not None:
            entry_name = getattr(self.entry, '__name__', type(self.entry).__name__)

        sample = next(iter(self.data.items()), None)
        key_type = None
        key_fields = []
        fields = {}
        if sample is not None:
            key, entry = sample
            key_type = type(key).__name__
            if hasattr(key, 'Z') and hasattr(key, 'N'):
                key_fields = ['Z', 'N']
                if hasattr(key, 'm'):
                    key_fields.append('m')
            elif hasattr(key, 'Z'):
                key_fields = ['Z']
            elif _is_dataclass(key) and not isinstance(key, type):
                key_fields = [field.name for field in _fields(key)]
            elif isinstance(key, tuple):
                key_fields = list(range(len(key)))

            field_info = {}
            if hasattr(entry, 'field_info') and callable(entry.field_info):
                field_info = entry.field_info()
            elif self.entry is not None and hasattr(self.entry, 'field_info'):
                field_info = self._entry_metadata('field_info')

            mapping = self._entry_as_mapping(entry)
            for name, value in mapping.items():
                info = field_info.get(name, {})
                field_schema = {
                    'type': info.get('type', type(value).__name__),
                    'sample_type': type(value).__name__,
                    'description': info.get('description', ''),
                }
                shape = getattr(value, 'shape', None)
                if shape is not None:
                    field_schema['sample_shape'] = list(shape)
                elif isinstance(value, (list, tuple)):
                    field_schema['sample_shape'] = [len(value)]
                fields[name] = field_schema
        elif self.entry is not None and hasattr(self.entry, 'field_info'):
            field_info = self._entry_metadata('field_info')
            for name, info in field_info.items():
                fields[name] = {
                    'type': info.get('type', 'Any'),
                    'description': info.get('description', ''),
                }
        if not fields and self.entry is not None:
            descriptions = getattr(self.entry, '_field_info', None) or {}
            fields = {
                name: {'type': 'Any', 'description': description}
                for name, description in descriptions.items()
            }

        module_name = type(self).__module__
        if module_name.startswith('riplpy.'):
            module_name = module_name[7:]
        return {
            'database_type': module_name,
            'entry_type': entry_name,
            'key_type': key_type,
            'key_fields': key_fields,
            'fields': fields,
            'capabilities': self.capabilities(),
        }

    def __repr__(self) -> str:
        """Return a string representation of the database."""
        class_name = type(self).__name__
        module_name = type(self).__module__

        # Try to get a short module path (e.g., 'masses.ame20' from 'riplpy.masses.ame20')
        if module_name.startswith('riplpy.'):
            module_name = module_name[7:]  # Remove 'riplpy.' prefix

        if not self.data:
            return f"<{class_name}: {module_name} (empty)>"
        if isinstance(self.data, ElementFiles):
            return f"<{class_name}: {module_name} ({repr(self.data)[1:-1]})>"
        count = len(self.data)

        # Try to get Z range for nuclide databases
        z_info = ""
        if self.data:
            keys = list(self.data.keys())
            if hasattr(keys[0], 'Z'):
                z_values = [k.Z for k in keys if hasattr(k, 'Z')]
                if z_values:
                    z_min, z_max = min(z_values), max(z_values)
                    z_info = f", Z={z_min}-{z_max}"

        return f"<{class_name}: {module_name} ({count} entries{z_info})>"

    def info(self) -> str:
        """Return detailed information about this database.

        Returns:
            A formatted string with database statistics and metadata.

        Examples:
            >>> print(db.info())
            Database: masses.ame20
            ----------------------------------------
            Type: Database
            Entries: 3558
            Z range: 0 - 118
            Entry type: Entry
            Fields: n, flag, Mexp, Err
        """
        lines = []
        class_name = type(self).__name__
        module_name = type(self).__module__
        if module_name.startswith('riplpy.'):
            module_name = module_name[7:]

        lines.append(f"Database: {module_name}")
        lines.append("-" * 40)
        lines.append(f"Type: {class_name}")
        lines.append(f"Entries: {len(self.data)}")

        # Z/A range for nuclide databases
        if self.data:
            keys = list(self.data.keys())
            if hasattr(keys[0], 'Z'):
                z_values = [k.Z for k in keys if hasattr(k, 'Z')]
                a_values = [k.A for k in keys if hasattr(k, 'A')]
                if z_values:
                    lines.append(f"Z range: {min(z_values)} - {max(z_values)}")
                if a_values:
                    lines.append(f"A range: {min(a_values)} - {max(a_values)}")

        # Entry type info
        if self.entry:
            entry_name = self.entry.__name__ if hasattr(self.entry, '__name__') else str(self.entry)
            lines.append(f"Entry type: {entry_name}")

            # Field names
            if hasattr(self.entry, 'fields') and callable(self.entry.fields):
                fields = self._entry_metadata('fields')
                lines.append(f"Fields: {', '.join(fields)}")

        return "\n".join(lines)

    def describe(self) -> str:
        """Return detailed field descriptions for entries in this database.

        Returns:
            A formatted string describing each field in the entry type.

        Examples:
            >>> print(db.describe())
            Entry Fields for: Entry
            ----------------------------------------
            n          : Nuclide - Target nucleus
            Mexp       : float   - Experimental mass excess [MeV]
            Err        : float   - Mass excess uncertainty [MeV]
        """
        lines = []

        if not self.entry:
            return "No entry type defined for this database."

        entry_name = self.entry.__name__ if hasattr(self.entry, '__name__') else str(self.entry)
        lines.append(f"Entry Fields for: {entry_name}")
        lines.append("-" * 40)

        # Get field info if available
        if hasattr(self.entry, 'field_info') and callable(self.entry.field_info):
            field_info = self._entry_metadata('field_info')
            for name, info in field_info.items():
                type_str = info.get('type', 'Any')
                # Simplify type strings
                type_str = type_str.replace("<class '", "").replace("'>", "")
                type_str = type_str.replace("riplpy.collections.", "")
                desc = info.get('description', '')

                if desc:
                    lines.append(f"  {name:12}: {type_str:10} - {desc}")
                else:
                    lines.append(f"  {name:12}: {type_str}")
        elif hasattr(self.entry, 'fields') and callable(self.entry.fields):
            # Fallback: just list field names
            for name in self.entry.fields():
                lines.append(f"  {name}")

        return "\n".join(lines)

    def _entry_metadata(self, name):
        """Read metadata from either class-based or packet entry APIs."""
        method = getattr(self.entry, name)
        try:
            return method()
        except TypeError:
            sample = next((value for value in self.data.values()
                           if not isinstance(value, list)), None)
            if sample is None:
                sample = next((item for value in self.data.values()
                               if isinstance(value, list) for item in value), None)
            if sample is None:
                descriptions = getattr(self.entry, '_field_info', None) or {}
                if name == 'field_info':
                    return {field: {'type': 'Any', 'description': description}
                            for field, description in descriptions.items()}
                if name == 'fields':
                    return list(descriptions)
                return {}
            return getattr(sample, name)()

    def sample(self, n: int = 1) -> object | list:
        """Return sample entry/entries from the database.

        Args:
            n: Number of samples to return (default: 1)

        Returns:
            Single entry if n=1, otherwise list of entries

        Examples:
            >>> entry = db.sample()
            >>> entries = db.sample(5)
        """
        if not self.data:
            return None if n == 1 else []

        import itertools
        keys = list(itertools.islice(self.data.keys(), n))

        if n == 1:
            return self.data[keys[0]]
        return [self.data[k] for k in keys]

    def head(self, n: int = 5) -> None:
        """Print the first n entries in a formatted table.

        Args:
            n: Number of entries to display (default: 5)

        Examples:
            >>> db.head()
            >>> db.head(10)
        """
        if not self.data:
            print("(empty database)")
            return

        keys = list(self.data.keys())[:n]
        for key in keys:
            entry = self.data[key]
            print(entry)
        if len(self.data) > n:
            print(f"... ({len(self.data) - n} more entries)")

    @_faithful.remember_source
    def load(self, fpath: str) -> None:
        """A generic function for Loading the database from an ASCII file into the data dictionary. 
           This method may need to be extended; it may not work in every case. 
           The success of loading depends sensitively on the structure of the input file.
        """
        self.data = {}
        data = type(self).reader(fpath) # This call returns the data dictionary, but not yet formatted for the db
        # Loop over the data entries
        for key in data.keys():
            # Properly format each entry for the specified db
            self.data[key] = self.entry(**data[key])

    @_faithful.keep_layout
    def save(self, fpath: str) -> None:
        """Save the database to an ASCII file when a writer is available.

        Raises:
            NotImplementedError: This database format is read-only.
        """
        writer = getattr(type(self), 'writer', None)
        if writer is None:
            raise NotImplementedError(
                f"{type(self).__name__} does not support save(); "
                "this database format is read-only."
            )
        writer(fpath, self.data)

    @classmethod
    def _key(cls, key: object) -> object:
        """Return the key of this table for a nuclide given by name, pair or number."""
        by_nuclide = issubclass(cls, NuclideDatabase) or (
            isinstance(cls.entry, type) and issubclass(cls.entry, NuclideDatabaseEntry))
        if by_nuclide and isinstance(key, (str, tuple, list, dict, _Integral)):
            return _Nuclide.parse(key)
        return key

    def get(self, key: object) -> object:
        """Return the entry from the database given the key.

        Args:
            key (object): The key to retrieve the entry. A table of nuclides also takes
                a name such as 'Pb-208' or a (Z, A) pair.

        Returns:
            object: The entry from the database.

        Raises:
            NucleusNotFoundError: If a nuclide is not found.
            ElementNotFoundError: If the key is not found in an ElementDatabase.
            KeyError: If the key is not found in a generic Database.
            ValueError: If a name or pair does not describe a nuclide.
        """
        key = self._key(key)
        try:
            return self.data[key]
        except KeyError:
            if not self.data:
                reason = f"because {self!r} has no data. Its file may be absent from this RIPL release."
            else:
                reason = "in database."
            if isinstance(self, NuclideDatabase) or isinstance(key, NucleusBase):
                raise NucleusNotFoundError(f"Nuclide with key {key} not found {reason}")
            elif isinstance(self, ElementDatabase):
                raise ElementNotFoundError(f"Element with key {key} not found {reason}")
            else:
                raise KeyError(f"Key {key} not found {reason}")

    def set(self, key: object, value: object) -> None:
        """Set the entry in the database given the key and value.

        In a table with several fits per key the value replaces the primary fit.
        """
        key = self._key(key)
        if hasattr(self, 'fits'):
            fits, primary = self.fits.get(key, []), self.data.get(key)
            if any(fit is primary for fit in fits):
                self.fits[key] = [value if fit is primary else fit for fit in fits]
            else:
                self.fits[key] = [value, *fits]
        self.data[key] = value

    def insert(self, key: object, value: object) -> None:
        """Insert the entry in the database given the key and value. """
        self.set(key, value)

    def remove(self, key: object) -> None:
        """Remove an existing entry in the database by providing a key (typically a nucleus-like) object. """
        key = self._key(key)
        self.data.pop(key)
        getattr(self, 'fits', {}).pop(key, None)

    def clear(self, ) -> None:
        """Clear the database. """
        del self.data
        self.data = {}
        if hasattr(self, 'fits'):
            self.fits = {}

    def _serialize_value(self, value: object) -> object:
        """Serialize a value for export to JSON/CSV.

        Handles Nuclide/Nucleus objects, nested dicts, lists, and dataclasses.
        """
        if value is None:
            return None
        elif isinstance(value, bool):
            return value
        elif isinstance(value, (int, float, str)):
            return value
        elif hasattr(value, 'Z') and hasattr(value, 'A') and hasattr(value, 'element_symbol'):
            # Nuclide / Nucleus / IsomericNucleus -- has the full nuclear-id
            # surface. Other Z/A-bearing objects (e.g. coupled-channel
            # ``RotationalIsotope``) fall through to the dataclass / vars()
            # path below so all their fields are serialized.
            return {'Z': value.Z, 'A': value.A, 'symbol': value.element_symbol}
        elif isinstance(value, Element):
            return {'Z': value.Z, 'symbol': value.symbol}
        elif hasattr(value, 'item') and hasattr(value, 'dtype') and getattr(value, 'shape', None) == ():
            # 0-d numpy scalar -> native Python scalar
            return value.item()
        elif hasattr(value, 'tolist') and hasattr(value, 'dtype'):
            # numpy ndarray -> nested Python list (round-trippable)
            return self._serialize_value(value.tolist())
        elif hasattr(value, 'as_dict'):
            # DatabaseEntry / PacketEntry instance
            return {k: self._serialize_value(v) for k, v in value.as_dict.items()}
        elif _is_dataclass(value) and not isinstance(value, type):
            # Dataclass instance
            return {f.name: self._serialize_value(getattr(value, f.name)) for f in _fields(value)}
        elif isinstance(value, dict):
            return {k: self._serialize_value(v) for k, v in value.items()}
        elif isinstance(value, (list, tuple)):
            return [self._serialize_value(v) for v in value]
        else:
            return str(value)

    @staticmethod
    def _entry_as_mapping(entry: object) -> dict:
        """Return an entry's fields as a plain dict, whatever its container.

        Handles dataclass entries, ``PacketEntry``/objects with ``as_dict``,
        bare ``dict`` packets, and falls back to ``vars()`` for plain objects.
        """
        if hasattr(entry, 'as_dict'):
            return entry.as_dict
        if isinstance(entry, dict):
            return dict(entry)
        try:
            return vars(entry)
        except TypeError:
            return {'value': entry}

    def _flatten_entry(self, entry: object, prefix: str = '',
                       stringify_sequences: bool = True) -> dict:
        """Flatten an entry into a single-level dictionary for tabular export.

        Nested structures are flattened with dot notation (e.g., 'inner.E[MeV]').

        Args:
            entry: A dataclass entry, ``PacketEntry``, or dict packet.
            prefix: Key prefix used during recursion.
            stringify_sequences: If True (CSV), list/array values are stored as
                JSON strings so each cell is scalar. If False (DataFrame), they
                are kept as native Python lists so downstream code can consume
                the arrays directly.
        """
        flat = {}
        entry_dict = self._entry_as_mapping(entry)

        for key, value in entry_dict.items():
            full_key = f"{prefix}{key}" if prefix else key

            if value is None:
                flat[full_key] = None
            elif isinstance(value, bool):
                flat[full_key] = value
            elif isinstance(value, (int, float, str)):
                flat[full_key] = value
            elif hasattr(value, 'Z') and hasattr(value, 'A'):
                # Nucleus-like object - expand to Z, A, symbol
                flat[f"{full_key}.Z"] = value.Z
                flat[f"{full_key}.A"] = value.A
                flat[f"{full_key}.symbol"] = value.element_symbol
            elif isinstance(value, Element):
                flat[f"{full_key}.Z"] = value.Z
                flat[f"{full_key}.symbol"] = value.symbol
            elif hasattr(value, 'item') and hasattr(value, 'dtype') and getattr(value, 'shape', None) == ():
                # 0-d numpy scalar
                flat[full_key] = value.item()
            elif hasattr(value, 'tolist') and hasattr(value, 'dtype'):
                # numpy ndarray
                lst = value.tolist()
                flat[full_key] = _json.dumps(lst) if stringify_sequences else lst
            elif _is_dataclass(value) and not isinstance(value, type):
                # Recursively flatten nested dataclass
                nested = self._flatten_entry(value, prefix=f"{full_key}.",
                                             stringify_sequences=stringify_sequences)
                flat.update(nested)
            elif hasattr(value, 'as_dict'):
                # Nested PacketEntry / Entry
                nested = self._flatten_entry(value, prefix=f"{full_key}.",
                                             stringify_sequences=stringify_sequences)
                flat.update(nested)
            elif isinstance(value, dict):
                for k, v in value.items():
                    if isinstance(v, (list, tuple)):
                        flat[f"{full_key}.{k}"] = (
                            _json.dumps(self._serialize_value(v))
                            if stringify_sequences else self._serialize_value(v)
                        )
                    else:
                        flat[f"{full_key}.{k}"] = self._serialize_value(v)
            elif isinstance(value, (list, tuple)):
                serial = self._serialize_value(value)
                flat[full_key] = _json.dumps(serial) if stringify_sequences else serial
            else:
                flat[full_key] = str(value)

        return flat

    def iter_entries(self, explode_lists: bool = False):
        """Iterate over ``(key, entry)`` pairs without copying the database.

        Args:
            explode_lists: If True, emit one pair for each member when a
                database value is a list (as in the PSF measurements table).
                If False, yield the stored value as-is.

        Iteration avoids building a second full list of records. The database
        itself is still loaded in memory.
        """
        for key, value in self.data.items():
            if explode_lists and isinstance(value, list):
                for item in value:
                    yield key, item
            else:
                yield key, value

    def iter_records(self, flatten: bool = False, *, all_fits: bool = True):
        """Iterate over serialized records without materializing a list.

        Args:
            flatten: If True, return tabular records with dotted field names;
                otherwise return JSON-compatible nested dictionaries.
            all_fits: Include every source fit or measurement by default.
                Pass False for the primary fit (the first item for list-valued
                records). Multi-record rows carry a zero-based occurrence ID.
        """
        for mapping in self._iter_export_rows(all_fits):
            if flatten:
                yield self._flatten_entry(mapping, stringify_sequences=False)
            else:
                yield self._serialize_value(mapping)

    def _iter_export_entries(self):
        """Backward-compatible internal alias for exploded export entries.

        Databases that store *multiple* datasets per key as a ``list`` (e.g.
        the PSF experimental database, which holds several measurements per
        nucleus) are exploded into one record per dataset so every export
        format yields a uniform, flat row/record stream.
        """
        yield from self.iter_entries(explode_lists=True)

    def _iter_export_rows(self, all_fits):
        """Return export mappings using the same fit selection for every format."""
        fits = getattr(self, 'fits', {})
        for key, entry in self.data.items():
            records = fits.get(key) or (entry if isinstance(entry, list) else None)
            if records is None:
                yield self._export_mapping(key, entry)
                continue
            if all_fits:
                selected = enumerate(records)
            elif isinstance(entry, list):
                selected = enumerate(records[:1])
            else:
                occurrence = next((i for i, record in enumerate(records) if record is entry), None)
                selected = ((occurrence, entry),)
            for occurrence, record in selected:
                mapping = self._export_mapping(key, record)
                if occurrence is not None:
                    mapping = {**mapping, 'occurrence': occurrence}
                yield mapping

    @staticmethod
    def _export_mapping(key, entry):
        """Include nucleus identity held by a database key in exports."""
        mapping = Database._entry_as_mapping(entry)
        if hasattr(key, 'Z') and hasattr(key, 'A') and 'n' not in mapping:
            mapping = {'n': key, **mapping}
        return mapping

    def to_csv(self, fpath: str, *, all_fits: bool = True) -> None:
        """Export the database to a CSV file.

        Args:
            fpath: Path to the output CSV file.
            all_fits: Export every fit. Set False to export primary fits.
        """
        if not self.data:
            with open_output(fpath, checksum=False):
                return

        def csv_rows():
            for mapping in self._iter_export_rows(all_fits):
                yield self._flatten_entry(mapping, stringify_sequences=True)

        # Discover columns in a first pass; write rows in a second pass so
        # large databases do not require a second full in-memory row list.
        all_columns = set()
        for row in csv_rows():
            all_columns.update(row.keys())

        # Sort columns for consistent output
        # Put Z, A, symbol first if present, then sort alphabetically
        priority_cols = ['n.Z', 'n.A', 'n.symbol', 'Z', 'A', 'symbol']
        sorted_cols = []
        for col in priority_cols:
            if col in all_columns:
                sorted_cols.append(col)
                all_columns.discard(col)
        sorted_cols.extend(sorted(all_columns))

        # Write CSV
        with open_output(fpath, checksum=False, newline='') as fp:
            writer = _csv.DictWriter(fp, fieldnames=sorted_cols, extrasaction='ignore')
            writer.writeheader()
            for row in csv_rows():
                writer.writerow(row)

    def to_json(self, fpath: str, indent: int = 2, *, all_fits: bool = True) -> None:
        """Export the database to a JSON file.

        Args:
            fpath: Path to the output JSON file.
            indent: Number of spaces for indentation (default: 2).
            all_fits: Export every fit. Set False to export primary fits.
        """
        if not self.data:
            with open_output(fpath, checksum=False) as fp:
                _json.dump([], fp)
            return

        with open_output(fpath, checksum=False) as fp:
            fp.write('[')
            first = True
            for entry in self.iter_records(all_fits=all_fits):
                if not first:
                    fp.write(',')
                if indent is not None:
                    pad = ' ' * indent
                    fp.write('\n' + pad)
                    encoded = _json.dumps(entry, indent=indent)
                    fp.write(encoded.replace('\n', '\n' + pad))
                else:
                    _json.dump(entry, fp)
                first = False
            if not first and indent is not None:
                fp.write('\n')
            fp.write(']')

    def to_dataframe(self, *, all_fits: bool = True) -> "pandas.DataFrame":
        """Export flattened records with declared units in DataFrame attrs.

        Args:
            all_fits: Export every fit. Set False to export primary fits.

        Returns:
            pandas.DataFrame: A DataFrame with flattened entry data.

        Raises:
            ImportError: If pandas is not installed.
        """
        try:
            import pandas as pd
        except ImportError:
            raise ImportError(
                "pandas is required for to_dataframe(). Install the optional "
                "DataFrame support with: pip install 'riplpy[dataframe]' "
                "(or directly: pip install pandas)"
            )

        if not self.data:
            return pd.DataFrame()

        df = pd.DataFrame(self.iter_records(flatten=True, all_fits=all_fits))

        # Reorder columns: Z, A, symbol first
        priority_cols = ['n.Z', 'n.A', 'n.symbol', 'Z', 'A', 'symbol']
        existing_priority = [col for col in priority_cols if col in df.columns]
        other_cols = sorted([col for col in df.columns if col not in priority_cols])
        df = df[existing_priority + other_cols]
        metadata = self._entry_metadata('field_info') if hasattr(self.entry, 'field_info') else {}
        units = {}
        for field, info in metadata.items():
            description = info.get('description', '')
            _, separator, unit = description.rpartition(' [')
            if field in df.columns and separator and unit.endswith(']'):
                units[field] = unit[:-1]
        df.attrs['units'] = units
        df.attrs['fit_selection'] = 'all' if all_fits else 'primary'
        return df

    def to_list(self, *, all_fits: bool = True) -> list:
        """Export the database as a list of serialized entry dictionaries.

        Pass all_fits=False to export primary fits only.
        """
        return list(self.iter_records(all_fits=all_fits))

    def to_flat_list(self, *, all_fits: bool = True) -> list:
        """Export the database as a list of flattened entry dictionaries.

        Nested structures are flattened with dot notation (e.g., 'inner.E[MeV]').

        Pass all_fits=False to export primary fits only.
        """
        return list(self.iter_records(flatten=True, all_fits=all_fits))

    def to_numpy(self, structured: bool = True, *, all_fits: bool = True):
        """Export the database as a numpy array for ML/AI pipelines.

        Args:
            structured: If True (default), return a numpy *structured* (record)
                array mirroring :meth:`to_dataframe`: every column is preserved
                with the nuclide Z/A/symbol columns first, named fields, and
                per-column dtypes inferred (all-int -> int64, numeric with gaps
                -> float64 with NaN, list/spectral fields -> object). Access a
                column by name, e.g. ``arr['Mexp']``.

                If False, return ``(X, columns)`` where ``X`` is a dense
                float64 2-D feature matrix of the *numeric* columns only
                (missing values become NaN) and ``columns`` is the list of
                column names. Non-numeric (string) and list-valued columns are
                dropped, so ``X`` is model-ready.
            all_fits: Export every fit. Set False to export primary fits.

        Returns:
            numpy.ndarray when ``structured`` is True; otherwise a
            ``(numpy.ndarray, list[str])`` tuple.

        Raises:
            ImportError: If numpy is not installed.

        Examples:
            >>> arr = db.to_numpy()
            >>> arr['Mexp']                     # float64 column
            >>> X, cols = db.to_numpy(structured=False)
            >>> X.shape                         # (n_rows, n_numeric_cols)
        """
        try:
            import numpy as np
        except ImportError:
            raise ImportError(
                "numpy is required for to_numpy(). Install the optional array "
                "support with: pip install 'riplpy[numpy]' "
                "(or directly: pip install numpy)"
            )

        rows = self.to_flat_list(all_fits=all_fits)

        # Column ordering mirrors to_dataframe: Z/A/symbol first, then sorted.
        all_cols = set()
        for row in rows:
            all_cols.update(row.keys())
        priority_cols = ['n.Z', 'n.A', 'n.symbol', 'Z', 'A', 'symbol']
        ordered = [c for c in priority_cols if c in all_cols]
        ordered += sorted(c for c in all_cols if c not in priority_cols)

        # Per-column value vectors (a missing key in a row becomes None).
        col_values = {c: [row.get(c) for row in rows] for c in ordered}

        def _classify(values):
            """Return (numpy dtype, normalized values) for one column."""
            non_none = [v for v in values if v is not None]
            is_numeric = bool(non_none) and all(
                isinstance(v, (int, float)) for v in non_none
            )
            if is_numeric:
                all_int = all(isinstance(v, int) for v in non_none)
                if all_int and None not in values:
                    return np.int64, [int(v) for v in values]
                return np.float64, [
                    float(v) if v is not None else np.nan for v in values
                ]
            return object, list(values)

        if not structured:
            numeric_cols = [
                c for c in ordered if _classify(col_values[c])[0] is not object
            ]
            X = np.empty((len(rows), len(numeric_cols)), dtype=np.float64)
            for j, c in enumerate(numeric_cols):
                X[:, j] = [
                    float(v) if v is not None else np.nan
                    for v in col_values[c]
                ]
            return X, numeric_cols

        if not ordered:
            return np.empty((len(rows),), dtype=object)

        fields = []
        normalized = {}
        for c in ordered:
            dt, vals = _classify(col_values[c])
            fields.append((c, dt))
            normalized[c] = (dt, vals)

        arr = np.empty(len(rows), dtype=fields)
        for c in ordered:
            dt, vals = normalized[c]
            if dt is object:
                # Assign element-by-element so list/array cells are stored as
                # objects rather than being broadcast into the field.
                col = np.empty(len(rows), dtype=object)
                for i, v in enumerate(vals):
                    col[i] = v
                arr[c] = col
            else:
                arr[c] = np.asarray(vals, dtype=dt)
        return arr

    def filter(self, predicate=None, **kwargs) -> "Database":
        """Filter database entries and return a new database with matching entries.

        Can filter using a predicate function or keyword arguments for common filters.

        Args:
            predicate: A callable that takes an entry and returns True/False.
                       If provided, kwargs are ignored.
            **kwargs: Keyword filters. Supported filters depend on entry type:
                - Z: Filter by atomic number (for nuclide databases)
                - A: Filter by mass number (for nuclide databases)
                - N: Filter by neutron number (for nuclide databases)
                - Any entry attribute: Filter by exact value match

        Returns:
            A new Database instance containing only matching entries

        Examples:
            >>> # Filter by Z (all lead isotopes)
            >>> pb_db = db.filter(Z=82)

            >>> # Filter by predicate (neutron-rich nuclei)
            >>> neutron_rich = db.filter(lambda e: e.n.N > e.n.Z)

            >>> # Filter by multiple criteria
            >>> heavy_pb = db.filter(Z=82, A=lambda a: a > 200)

            >>> # Chain filters
            >>> result = db.filter(Z=82).filter(lambda e: e.Mth < -10)
        """
        if predicate is None:
            self._check_filter_keywords(kwargs)
        elif not callable(predicate):
            raise TypeError('filter() takes a function or keywords, such as filter(Z=82).')

        # Create a new database of the same type
        result = type(self)()
        items = self.data.items()
        if predicate is None and 'Z' in kwargs and isinstance(self.data, ElementFiles):
            Z = kwargs['Z']
            items = self.data.items_of(Z if callable(Z) else Z.__eq__)

        for key, entry in items:
            # If predicate is provided, use it directly
            if predicate is not None:
                if predicate(entry):
                    result.data[key] = entry
                continue

            # Otherwise, apply keyword filters
            if self._matches_filters(key, entry, **kwargs):
                result.data[key] = entry

        return result

    def _check_filter_keywords(self, kwargs) -> None:
        """Raise TypeError for keyword filters that are not entry attributes.

        Without this check a misspelled keyword (or ``func=`` in place of the
        positional predicate) matches nothing and returns an empty database,
        which is indistinguishable from a valid empty answer.
        """
        for name in ('Z', 'A', 'N'):
            value = kwargs.get(name, 0)
            if not callable(value) and not isinstance(value, _Real):
                raise TypeError(f'filter() takes a number or a function for {name}, such as '
                                f'{name}=82 or {name}=lambda {name}: {name} in (50, 82).')
        entry_cls = self.entry
        if all(name in ('Z', 'A', 'N') for name in kwargs):
            return
        sample = next(iter(self.data.values()), None)
        if entry_cls is None and sample is not None:
            entry_cls = type(sample)
        if entry_cls is None:
            return  # Empty database of unknown entry type: nothing to check

        known = {'Z', 'A', 'N'}
        if _is_dataclass(entry_cls):
            known.update(f.name for f in _fields(entry_cls))
        for name in kwargs:
            if name in known or hasattr(entry_cls, name):
                continue
            if sample is not None and hasattr(sample, name):
                continue
            raise TypeError(
                f"filter() got an unknown keyword {name!r}: it is not an "
                f"attribute of {entry_cls.__name__}. Pass a predicate "
                f"function positionally, e.g. filter(lambda e: ...)."
            )

    def _matches_filters(self, key, entry, **kwargs) -> bool:
        """Check if an entry matches the given keyword filters."""
        for filter_key, filter_value in kwargs.items():
            # Handle nucleus-related filters (Z, A, N)
            if filter_key in ('Z', 'A', 'N'):
                # Get the nucleus from either the key or entry
                nucleus = None
                if hasattr(key, filter_key):
                    nucleus = key
                elif hasattr(entry, 'n') and hasattr(entry.n, filter_key):
                    nucleus = entry.n
                elif hasattr(entry, filter_key):
                    nucleus = entry

                if nucleus is None:
                    return False

                actual_value = getattr(nucleus, filter_key)

                # Support callable filter values
                if callable(filter_value):
                    if not filter_value(actual_value):
                        return False
                elif actual_value != filter_value:
                    return False

            # Handle entry attribute filters
            elif hasattr(entry, filter_key):
                actual_value = getattr(entry, filter_key)

                # Support callable filter values
                if callable(filter_value):
                    if not filter_value(actual_value):
                        return False
                elif actual_value != filter_value:
                    return False

            else:
                # Filter key not found on entry
                return False

        return True

    def filter_by_range(self, attr: str, min_val=None, max_val=None) -> "Database":
        """Filter entries where an attribute falls within a range.

        Args:
            attr: Attribute name to filter on (can use 'Z', 'A', 'N' for nucleus attrs)
            min_val: Minimum value (inclusive). If None, no lower bound.
            max_val: Maximum value (inclusive). If None, no upper bound.

        Returns:
            A new Database instance containing only matching entries

        Examples:
            >>> # Nuclei with Z between 80 and 90
            >>> db.filter_by_range('Z', 80, 90)

            >>> # Entries with mass excess less than 0
            >>> db.filter_by_range('Mth', max_val=0)
        """
        result = type(self)()
        items = self.data.items()
        if attr == 'Z' and isinstance(self.data, ElementFiles):
            items = self.data.items_of(lambda Z: ((min_val is None or Z >= min_val)
                                                  and (max_val is None or Z <= max_val)))
        for key, entry in items:
            # Try to get value from nucleus first, then from entry
            value = None
            if attr in ('Z', 'A', 'N'):
                value = getattr(key, attr, None)
            if attr in ('Z', 'A', 'N') and hasattr(entry, 'n'):
                value = value if value is not None else getattr(entry.n, attr, None)
            if value is None:
                value = getattr(entry, attr, None)
            if (value is not None
                    and (min_val is None or value >= min_val)
                    and (max_val is None or value <= max_val)):
                result.data[key] = entry
        return result

    def find(self, predicate) -> object | None:
        """Find the first entry matching the predicate.

        Args:
            predicate: A callable that takes an entry and returns True/False

        Returns:
            The first matching entry, or None if no match found

        Examples:
            >>> # Find the first nucleus with A > 250
            >>> entry = db.find(lambda e: e.n.A > 250)
        """
        for entry in self.data.values():
            if predicate(entry):
                return entry
        return None

    def count(self, predicate=None, **kwargs) -> int:
        """Count entries matching the filter criteria.

        Args:
            predicate: A callable that takes an entry and returns True/False
            **kwargs: Keyword filters (same as filter())

        Returns:
            Number of matching entries

        Examples:
            >>> # Count lead isotopes
            >>> db.count(Z=82)
            41
        """
        return len(self.filter(predicate, **kwargs).data)

    def __len__(self) -> int:
        """Return the number of entries in the database."""
        return len(self.data)

    def __bool__(self) -> bool:
        """Return whether the database has entries, without reading all of them."""
        return bool(self.data)

    def __contains__(self, key) -> bool:
        """Check if a key exists in the database."""
        return self._key(key) in self.data

    def contains(self, key) -> bool:
        """Check if a key exists in the database.

        This is an explicit method version of the `in` operator.

        Args:
            key: The key to check (typically a Nuclide or element number)

        Returns:
            True if the key exists in the database, False otherwise

        Examples:
            >>> n = Nuclide(Z=82, A=208)
            >>> db.contains(n)
            True
            >>> n in db  # Equivalent using `in` operator
            True
        """
        return key in self

    def __iter__(self, ) -> iter:
        """Return the list of keys for the data property as an iterable. """
        return iter(self.data.keys())


class NuclideDatabase(Database):
    """Data in this type of RIPL database are accessible via a single nucleus. """

    def _load_element_files(self, paths) -> None:
        """Register files named ``zNNN`` for reading when their element is first used.

        A file with another name is read at once, and so is every file if the
        database already holds entries.
        """
        for folder in sorted({_os.path.dirname(path) for path in paths}):
            warn_missing_files(folder)
        for path in paths:
            if not _os.path.getsize(path):
                open_input(path).close()  # Warns if the published file is not empty.
        paths = [path for path in paths if _os.path.getsize(path)]
        files = {}
        if not self.data:
            for path in paths:
                Z = _element_of_file(path)
                if Z is not None:
                    files[Z] = path
            self.data = ElementFiles(type(self), files)
        for path in paths:
            if path not in files.values():
                self.load(path)

    @property
    def nuclei(self, ) -> list:
        """Return the list of nuclei in the database. """
        return list(self.data.keys())

    def insert_by_entry(self, entry: object) -> None:
        """Insert a new entry into the database. """
        # Check that a proper entry has been provided
        if isinstance(entry, self.entry):
            # Insert the entry by its nucleus; this may overwrite an existing entry
            self.set(entry.n, entry)
        else:
            raise TypeError(f"Entry must be of type = ({type(self.entry)}); given = ({type(entry)})!")

    def remove_by_entry(self, entry: object) -> None:
        """Remove an existing entry in the database. """
        # Check that a proper entry has been provided
        if hasattr(entry, 'n'):
            try:
                self.remove(entry.n)
            except KeyError:
                raise NucleusNotFoundError(f"Nuclide {entry.n} not found in database.")
        else:
            raise TypeError("Entry object must have a nucleus property!")


class ElementDatabase(Database):
    """Data  in this type of RIPL database are accessible through an element number. """

    @property
    def elements(self, ) -> list:
        """Return the list of elements in the database. """
        return list(self.data.keys())

    def insert_by_entry(self, entry: object) -> None:
        """Insert a new entry into the database. """
        # Check that a proper entry has been provided
        if isinstance(entry, self.entry):
            # Insert the entry by its nucleus; this may overwrite an existing entry
            self.data[entry.Z] = entry
        else:
            raise TypeError(f"Entry must be of type = ({type(self.entry)}); given = ({type(entry)})!")

    def remove_by_entry(self, entry: object) -> None:
        """Remove an existing entry, which is keyed by element number (Z).

        The entry's ``Z`` is used when present; otherwise its element symbol
        (``sym``/``symbol``) or ``name`` is resolved to a ``Z``. Raises
        ElementNotFoundError if the element is not in the database (or is not a
        recognized symbol/name), matching :meth:`get`'s contract.
        """
        # Resolve the element key (Z) from whatever identifier the entry carries.
        if getattr(entry, 'Z', None) is not None:
            z = entry.Z
            ident = entry.Z
        else:
            from riplpy.elements import Elements
            sym = getattr(entry, 'sym', None) or getattr(entry, 'symbol', None)
            name = getattr(entry, 'name', None)
            if sym is not None:
                ident = sym
                z = Elements.SymtoZ.get(str(sym).capitalize())
            elif name is not None:
                ident = name
                z = Elements.NametoZ.get(str(name).capitalize())
            else:
                raise TypeError("Entry object must have an element number, symbol, or name!")
            if z is None:
                raise ElementNotFoundError(f"Element '{ident}' is not a recognized symbol or name.")

        try:
            self.data.pop(z)
        except KeyError:
            raise ElementNotFoundError(f"Element {ident} not found in database.")


class _DbAccessor:
    """A pass-through object which enables dynamic Database access.

    Canonical databases are stored as plain attributes. Shorthand/longhand
    aliases (e.g. ``frdm12`` -> ``frdm2012``) can be registered with
    :meth:`add_alias`; an alias resolves to its canonical attribute on access
    (``db.frdm12``) but is NOT listed by iteration, so ``list_databases`` keeps
    showing one canonical name per database.
    """

    def __init__(self, ) -> None:
        """Store dynamically assigned attributes and aliases separately. """
        super().__setattr__("_attributes", set())
        super().__setattr__("_aliases", {})
        # Databases a section loader found no file for and did not create.
        super().__setattr__("_absent", ())

    def __setattr__(self, name, value):
        """Set attribute so long as it isn't protected. """
        if name not in ("_attributes", "_aliases", "_absent") and not name.startswith("__"):
            self._attributes.add(name)
        super().__setattr__(name, value)

    def __delattr__(self, name):
        """Remove an attribute and its name from the public database index."""
        if name in ("_attributes", "_aliases", "_absent"):
            raise AttributeError(f"Cannot delete protected accessor attribute {name!r}")
        super().__delattr__(name)
        if not name.startswith("__"):
            self._attributes.discard(name)

    def __getattr__(self, name):
        """Resolve a registered alias to its canonical attribute.

        Only invoked when normal attribute lookup fails, so canonical
        databases never reach here.
        """
        aliases = self.__dict__.get("_aliases", {})
        if name in aliases:
            return getattr(self, aliases[name])
        raise AttributeError(
            f"{type(self).__name__!r} object has no attribute {name!r}"
        )

    def add_alias(self, alias: str, canonical: str) -> None:
        """Register ``alias`` as another name for the ``canonical`` database. """
        self._aliases[alias] = canonical

    def resolve(self, name: str) -> str:
        """Return the canonical attribute name for a possibly-aliased name. """
        return self.__dict__.get("_aliases", {}).get(name, name)

    def has(self, name: str) -> bool:
        """True if ``name`` is a known database (canonical or alias). """
        return self.resolve(name) in self._attributes

    def __call__(self):
        """Iterate over assigned (canonical) attributes, in alphabetical order.

        The names are stored in a set, whose iteration order changes between
        runs; sorting makes every listing reproducible.
        """
        for attr_name in sorted(self._attributes):
            yield attr_name


def load(db_obj: Database, db_file_path: str) -> "Database":
    """Load the database into memory from a file path and return it. """
    db = db_obj()
    db.load(db_file_path)
    return db


def loader(directory: str = None, file_path: str = None, config: object = None, db_obj: object = None, file_path_key: str = None) -> "Database":
    """Load the database into memory from file path, directory, or configuration and return it.

    This is a more complex loader method. 
    The loading mechanism prioritizes the `file_path` argument first. If `file_path`
    is not provided, it attempts to construct the path using the `directory` argument.
    If neither is provided, it falls back to the default path from the configuration.

    Arguments:
        directory (str, optional): Path to the directory containing the data file.
        file_path (str, optional): Direct path to the data file.
        config (object, optional): Configuration object containing the data file path.
        database (object, optional): Database object to load the data into.
        file_path_key (str, optional): Key for the data file path in the configuration.
    Returns:
        Database: An instance of the Database class with the loaded data.

    Raises:
        FileFormatError: If the database file cannot be loaded.
        RiplFileNotFoundError: If the database file cannot be found.
    """
    db_path = None
    if file_path:
        db_path = file_path
    else:
        # Resolve the file through the shared layout catalog. This honors an
        # explicit directory, detects RIPL-3/RIPL-4 filenames, and keeps the
        # version-specific path rules out of individual readers.
        try:
            resolved = config.resolve_directory(directory)
            resolver = getattr(config, 'resolve_data_file_path', None)
            if resolver is not None:
                db_path = resolver(file_path_key, directory=resolved)
        except (ValueError, ImportError):
            resolved = None
            resolver = None
        if resolver is None and resolved is not None:
            rel = None
            try:
                rel = config.DATA_FILES.get(file_path_key)
            except (AttributeError, KeyError):
                rel = None
            if resolved and rel:
                db_path = _os.path.join(resolved, rel)

    if db_path and _os.path.exists(db_path):
        try:
            return load(db_obj, db_path)
        except Exception as e:
            raise FileFormatError(f"Failed to load {file_path_key} data from {db_path}: {e}")

    raise RiplFileNotFoundError(f"Unable to find or load {file_path_key} data file. Please provide a valid path or set RIPL_LOCATION.")
