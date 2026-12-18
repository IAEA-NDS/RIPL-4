"""The fast Fortran formatter must write exactly what fortranformat writes.

Every format that RIPLpy writes with is tried with random values, values that
lie exactly on a rounding boundary, values that do not fit their field, missing
values, negative zero and numbers of other types.
"""
import importlib
import math
import os
import random

import fortranformat as ff
import pytest

from riplpy import db

MODULES = ('gamma.gdr', 'gamma.legacy_exp', 'gamma.gsf', 'fission.empire', 'fission.bskg3', 'fission.hfb', 'fission.d1m',
           'densities.shell_corr', 'densities.bsfg', 'densities.ct', 'densities.egsm_norm', 'levels.discrete',
           'levels.ct', 'masses.ab', 'masses.ws4', 'masses.deformations', 'masses.hfb27', 'masses.bskg3', 'masses.d1m',
           'masses.frdm95', 'masses.frdm12', 'masses.hfb14', 'masses.ame20', 'masses.density_d1m',
           'masses.density_bskg3')
EXTRA = ('(e12.3)', '(1pe10.3)', '(1p,e9.2)', '(e8.1)', '(f4.3)', '(f3.1)', '(i1)', '(a)', '(a3)', '(f7.3,2x,i4)')


def _writers():
    found = {}
    for name in MODULES:
        module = importlib.import_module(f'riplpy.{name}')
        for value in vars(module).values():
            if isinstance(value, ff.FortranRecordWriter):
                found[value._format] = value
    for text in EXTRA:
        found[text] = ff.FortranRecordWriter(text)
    return list(found.values())


def _number(rng, kind, places):
    choice = rng.random()
    if choice < 0.05:
        return rng.choice([0.0, -0.0, 0, None])
    if kind == 'I':
        return rng.choice([rng.randint(-10 ** rng.randint(0, 9), 10 ** rng.randint(0, 9)),
                           rng.uniform(-999, 999)])
    if choice < 0.35 and places is not None:
        # On a rounding boundary of the field, or one unit of the last place from it
        base = round(rng.uniform(-1000, 1000), places) + 0.5 * 10 ** -places
        return rng.choice([base, math.nextafter(base, math.inf), math.nextafter(base, -math.inf)])
    if choice < 0.40:
        # A number whose decimal digits end in 5 exactly, which is a tie for some field
        value = rng.randint(1, 10 ** 6) / 2 ** rng.randint(1, 20)
        return -value if rng.random() < 0.5 else value
    if choice < 0.45:
        return rng.choice([0.5, 0.05, 0.005, 0.0005, 0.95, 0.995, 9.9995, 99.995, 0.0096, 0.00096, 1e-120, 1e120])
    value = 10 ** rng.uniform(-14, 14)
    return -value if rng.random() < 0.5 else value


def _values(rng, writer):
    from fortranformat._misc import expand_edit_descriptors
    values = []
    for ed in expand_edit_descriptors(writer._eds):
        kind = type(ed).__name__
        if kind == 'A':
            values.append(rng.choice([None, '', 'Fe', 'Pb208', '*07I', 'x' * rng.randint(0, 25)]))
        elif kind in ('I', 'F', 'E'):
            values.append(_number(rng, kind, getattr(ed, 'decimal_places', None)))
    if values and rng.random() < 0.3:
        values = values[:rng.randint(0, len(values))]  # A record that ends early
    return values


@pytest.mark.parametrize('writer', _writers(), ids=lambda w: w._format)
def test_fast_formatter_writes_what_fortranformat_writes(writer):
    rng = random.Random(writer._format)
    fast = 0
    for _ in range(3000):
        values = _values(rng, writer)
        numbers = [0 if v is None else v for v in values]
        assert db.write_fortran_record(writer, numbers) == writer.write(numbers), values
        assert db.write_fortran_record(writer, values) == db._blank_missing(writer, tuple(values)), values
        steps = db._fast_steps(writer)
        if steps:
            try:
                db._fast_record(steps, tuple(values), blank_none=True)
                fast += 1
            except db._NotFast:
                pass
    # The fast formatter is used for the formats of RIPL tables.
    if db._fast_steps(writer):
        assert fast > 2000


@pytest.mark.parametrize('text, value', [('(1pe13.5)', 1.015625), ('(1pe10.3)', 2.0625), ('(f6.3)', 0.0625),
                                         ('(f7.3)', -1.0625), ('(f8.4)', 0.03125), ('(e12.3)', 0.0625)])
def test_fast_formatter_rounds_an_exact_half_up(text, value):
    # Python's own formatting rounds these halves to even, fortranformat rounds them up.
    writer = ff.FortranRecordWriter(text)
    assert db.write_fortran_record(writer, [value]) == writer.write([value])


def test_fast_formatter_leaves_unusual_values_to_fortranformat():
    writer = ff.FortranRecordWriter('(f8.3,i4,e10.3)')
    for values in ([math.nan, 1, 1.0], [math.inf, 1, 1.0], [1.0, True, 1.0], [1.0, 1, -math.inf], [1.0, 2, 3.0, 4.0]):
        assert db.write_fortran_record(writer, values) == writer.write(values)


def test_text_kept_in_memory_is_not_written(tmp_path):
    # When a save compares two layouts of a table, the texts it compares stay in memory.
    path, other = tmp_path / 'table.dat', tmp_path / 'other.dat'
    with db._written_to_memory(str(path)) as kept:
        with db.open_output(str(path)) as fp:
            fp.write('one\n')
        with db.open_output(str(other)) as fp:
            fp.write('two\n')
    assert kept[os.path.realpath(path)] == b'one\n'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['other.dat', 'other.dat.sha256']
