# -*- coding: utf-8 -*-
"""Tables stored in one file per element are read one element at a time.

The level-density and discrete-level tables of RIPL-4 hold 2 GB of text. Reading
them all made riplpy.load() take a minute and 8 GB of memory.
"""

import copy
import pickle

import pytest

import riplpy
from riplpy.collections import Element, Nuclide
from riplpy.densities import bsk14_comb
from riplpy.exceptions import FileFormatError, NucleusNotFoundError
from riplpy.levels import discrete

ROW = '   0.25  0.500  1.00E+00 {:8.2E} 3.00E+00 1.00E+00 2.00E+00\n'


def _density_block(Z, A, parity, rho):
    return (f'                    *  Z={Z:3d} A={A:3d}: {parity}-Parity Spin-dependent Level Density [MeV-1]  *\n'
            ' U[MeV]  T[MeV]  NCUMUL   RHOOBS   RHOTOT     J=00     J=01\n' + ROW.format(rho) + '\n')


@pytest.fixture
def tree(tmp_path):
    """Three elements, with a different density for each nuclide."""
    folder = tmp_path / 'densities' / 'total' / 'bsk14-comb'
    folder.mkdir(parents=True)
    for Z in (28, 26, 27):
        (folder / f'z{Z:03d}.tab').write_text(''.join(
            _density_block(Z, A, parity, A) for A in (56, 57) for parity in ('Positive', 'Negative')))
    return tmp_path


@pytest.fixture
def reads(monkeypatch):
    """Names of the files read, in order."""
    names = []
    load = bsk14_comb.Database.load
    monkeypatch.setattr(bsk14_comb.Database, 'load',
                        lambda self, fpath: (names.append(fpath[-8:]), load(self, fpath))[1])
    return names


def test_a_lookup_reads_the_file_of_its_element_once(tree, reads):
    db = bsk14_comb.load_all(str(tree))
    assert reads == []
    assert db.get(Nuclide(Z=27, A=56)).get_total_density(0.25) == 112
    assert Nuclide(Z=27, A=57) in db
    assert db.filter(Z=27).nuclei == [Nuclide(Z=27, A=56), Nuclide(Z=27, A=57)]
    assert reads == ['z027.tab']
    with pytest.raises(NucleusNotFoundError):
        db.get(Nuclide(Z=29, A=63))
    assert reads == ['z027.tab']


def test_the_nuclides_are_listed_without_reading_the_table(tree, reads):
    db = bsk14_comb.load_all(str(tree))
    nuclides = [Nuclide(Z=Z, A=A) for Z in (26, 27, 28) for A in (56, 57)]
    assert bool(db)
    assert '3 element files, 0 read' in repr(db)
    assert len(db) == 6
    assert db.nuclei == list(db) == nuclides
    assert reads == []
    assert [entry.n for entry in db.data.values()] == nuclides
    assert sorted(reads) == ['z026.tab', 'z027.tab', 'z028.tab']
    assert db.nuclei == nuclides


def test_a_table_read_on_demand_can_be_edited_like_a_dictionary(tree):
    db = bsk14_comb.load_all(str(tree))
    iron, nickel, zinc = Nuclide(Z=26, A=56), Nuclide(Z=28, A=56), Nuclide(Z=30, A=64)
    entry = db.get(iron)
    db.set(zinc, entry)
    db.set(nickel, entry)
    db.remove(iron)
    assert db.get(nickel) is db.get(zinc) is entry
    assert iron not in db
    assert len(db) == 6
    assert dict(db.data) == db.data
    db.clear()
    assert len(db) == 0 and not db


def test_a_table_read_on_demand_can_be_copied_and_pickled(tree):
    db = bsk14_comb.load_all(str(tree))
    db.get(Nuclide(Z=26, A=56))
    for other in (copy.deepcopy(db), pickle.loads(pickle.dumps(db))):
        assert other.data == db.data


def test_a_file_that_cannot_be_read_is_named(tree, monkeypatch):
    read = bsk14_comb.Database.reader

    def refuse(path):
        if path.endswith('z026.tab'):
            raise PermissionError('Permission denied')
        return read(path)

    monkeypatch.setattr(bsk14_comb.Database, 'reader', staticmethod(refuse))
    db = bsk14_comb.load_all(str(tree))
    with pytest.raises(FileFormatError, match='z026.tab'):
        db.get(Nuclide(Z=26, A=56))
    assert db.get(Nuclide(Z=27, A=56)).n == Nuclide(Z=27, A=56)


def test_a_file_with_damaged_headings_gives_a_warning(tree):
    path = tree / 'densities' / 'total' / 'bsk14-comb' / 'z026.tab'
    path.write_text(path.read_text().replace('Z= 26', 'Z= xx'))
    db = bsk14_comb.load_all(str(tree))
    with pytest.warns(UserWarning, match='z026.tab could not be read'):
        assert Nuclide(Z=26, A=56) not in db
    assert db.get(Nuclide(Z=27, A=56)).n == Nuclide(Z=27, A=56)


def test_load_reads_no_element_file_until_it_is_needed(ripl_path, monkeypatch):
    """riplpy.load() must stay quick, and lookups after it must need no other step."""
    read = []
    for module in (discrete, riplpy.densities.hfb):
        load = module.Database.load
        monkeypatch.setattr(module.Database, 'load',
                            lambda self, fpath, load=load: (read.append(fpath), load(self, fpath))[1])
    with pytest.warns(riplpy.exceptions.MissingDataWarning):
        riplpy.load(ripl_path)
        riplpy.missing_databases()
        riplpy.list_databases(include_empty=False)
    assert read == []

    entry = riplpy.get_level_density(26, 56, model='bsk14_comb')
    direct = bsk14_comb.load_element(26, ripl_path).get(Nuclide(Z=26, A=56))
    assert entry == direct
    assert riplpy.levels.db.discrete.get(Nuclide(Z=26, A=56)).num_levels > 50
    assert riplpy.in_ripl(Element(Z=26))
    assert {path[-8:-4] for path in read} == {'z026'}


@pytest.mark.parametrize('name', ['bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb'])
def test_listed_nuclides_are_those_in_the_table(name, ripl_path):
    module = getattr(riplpy.densities, name)
    db = module.load_all(ripl_path)
    for Z in (26, 92):
        read = module.load_element(Z, ripl_path).nuclei
        assert [n for n in db.nuclei if n.Z == Z] == read


@pytest.mark.parametrize('module, folder, name', [
    (discrete, 'levels', 'z026.dat'), (bsk14_comb, 'densities/total/bsk14-comb', 'z026.tab')])
def test_a_file_of_one_element_does_not_take_another(module, folder, name, ripl_path, tmp_path):
    """A folder was listed with every cobalt nuclide twice after such a save."""
    import shutil
    copied = tmp_path / folder
    copied.mkdir(parents=True)
    for source in (name, name.replace('26', '27')):
        shutil.copy(f'{ripl_path}/{folder}/{source}', copied)
    before = (copied / name).read_bytes()
    db = module.load_all(str(tmp_path))
    with pytest.raises(ValueError, match='Z = 26'):
        db.save(str(copied / name))
    assert (copied / name).read_bytes() == before

    # The table of the element itself, and the whole table under another name.
    db.filter(Z=26).save(str(copied / name))
    db.save(str(tmp_path / f'both{copied.joinpath(name).suffix}'))
    again = module.load_all(str(tmp_path))
    assert len(again) == len(set(again.data)) == len(db)
    assert dict(again.data) == dict(db.data)
    both = module.Database()
    both.load(str(tmp_path / f'both{copied.joinpath(name).suffix}'))
    assert both.data == db.data

    # A folder that already has such a file: the listing and the lookups agree.
    shutil.copy(tmp_path / f'both{copied.joinpath(name).suffix}', copied / name)
    (copied / name.replace('26', '27')).unlink()
    damaged = module.load_all(str(tmp_path))
    with pytest.warns(UserWarning, match='other elements'):
        assert {n.Z for n in damaged.data} == {26}
    assert all(n in damaged for n in damaged.data)


def test_temporary_file_of_a_killed_save_is_not_read(tree):
    """It stays beside the table when the process is killed during save()."""
    folder = tree / 'densities' / 'total' / 'bsk14-comb'
    (folder / 'z026.tab.0123456789abcdef.tmp').write_text('half a ta')
    db = bsk14_comb.load_all(str(tree))
    assert len([n for n in db.data if n.Z == 26]) == len(bsk14_comb.load_element(26, str(tree)).data)
