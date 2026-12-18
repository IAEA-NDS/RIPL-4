import pytest

import riplpy
from riplpy import config
from riplpy.db import _DbAccessor
from riplpy.densities import egsm, shell_corr
from riplpy.fission import empirical, empirical_new, hfbpath, nld_fis
from riplpy.gamma import exp, gsf, legacy_exp
from riplpy.resonances import pwave, swave
from riplpy import masses


def test_top_level_load_applies_explicit_layout_to_sections(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', None)
    monkeypatch.setattr(riplpy, 'missing_databases', lambda directory=None: [])
    observed = []
    for name in riplpy.sections:
        section = getattr(riplpy, name)
        monkeypatch.setattr(section, 'db', _DbAccessor())
        monkeypatch.setattr(
            section, 'load',
            lambda directory=None, section_name=name: observed.append(
                (section_name, config.get_version(directory))
            ),
        )

    riplpy.load(str(tmp_path), quick=True, version='ripl3')

    assert set(observed) == {(name, 'ripl3') for name in riplpy.sections}


def test_detects_ripl3_from_legacy_markers(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', None)
    legacy = tmp_path / 'resonances' / 'resonances0.dat'
    legacy.parent.mkdir()
    legacy.touch()

    assert config.detect_version(str(tmp_path)) == 'ripl3'
    assert config.resolve_data_file_path(
        'resonances_swave', directory=str(tmp_path)
    ) == str(legacy)


def test_detects_ripl4_and_prefers_ripl4_candidate(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', None)
    current = tmp_path / 'masses' / 'mass-ame20.dat'
    current.parent.mkdir()
    current.touch()
    legacy = tmp_path / 'resonances' / 'resonances0.dat'
    legacy.parent.mkdir()
    legacy.touch()
    modern = tmp_path / 'resonances' / 'resonances_L0.dat'
    modern.touch()

    assert config.detect_version(str(tmp_path)) == 'ripl4'
    assert config.resolve_data_file_path(
        'resonances_swave', directory=str(tmp_path)
    ) == str(modern)


def test_explicit_ripl3_selection_prefers_legacy_candidate(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    current = tmp_path / 'masses' / 'mass-ame20.dat'
    current.parent.mkdir()
    current.touch()
    legacy = tmp_path / 'resonances' / 'resonances0.dat'
    legacy.parent.mkdir()
    legacy.touch()
    modern = tmp_path / 'resonances' / 'resonances_L0.dat'
    modern.touch()

    assert config.get_version(str(tmp_path)) == 'ripl3'
    assert config.resolve_data_file_path(
        'resonances_swave', directory=str(tmp_path)
    ) == str(legacy)


@pytest.mark.parametrize(('version', 'expected'), [
    (3, 'ripl3'), ('RIPL-3', 'ripl3'), ('ripl4', 'ripl4'), ('auto', None),
])
def test_normalizes_version_selection(version, expected):
    assert config._normalize_version(version) == expected


def test_unknown_tree_has_no_guessed_version(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', None)
    assert config.detect_version(str(tmp_path)) is None
    assert config.get_version(str(tmp_path)) is None


def test_mass_loader_uses_only_ripl3_models(monkeypatch, tmp_path):
    """RIPL-3 loads its own mass models and skips RIPL-4 mass models."""
    monkeypatch.setattr(masses, '_get_version', lambda directory: 'ripl3')
    observed = []

    def fake_safe_load(name, loader, directory):
        observed.append(name)
        return loader.keywords['db_obj']()

    monkeypatch.setattr(masses, '_safe_load', fake_safe_load)
    masses.load_only_masses(str(tmp_path))

    assert observed == ['FRDM1995', 'HFB14']
    assert len(masses.db.frdm1995) == 0
    assert len(masses.db.hfb14) == 0
    for name in ('ame20', 'bskg3', 'd1m', 'frdm2012', 'hfb27', 'ws4'):
        assert len(getattr(masses.db, name)) == 0


def test_mass_loader_keeps_legacy_models_optional_in_ripl4(monkeypatch, tmp_path):
    monkeypatch.setattr(masses, '_get_version', lambda directory: 'ripl4')
    observed = []

    def fake_safe_load(name, loader, directory):
        observed.append(name)
        return loader.keywords['db_obj']()

    monkeypatch.setattr(masses, '_safe_load', fake_safe_load)
    masses.load_only_masses(str(tmp_path))

    assert {'FRDM1995', 'HFB14', 'FRDM2012', 'AME2020'} <= set(observed)


def test_missing_ground_state_deformations_do_not_abort_mass_section(
        monkeypatch, tmp_path):
    monkeypatch.setattr(masses, 'db', _DbAccessor())
    monkeypatch.setattr(masses, 'load_only_masses', lambda directory: None)
    monkeypatch.setattr(masses.ab, 'load', lambda directory: masses.ab.Database())

    masses.load(directory=str(tmp_path))

    assert isinstance(masses.db.deformations, masses.deformations.Database)
    assert len(masses.db.deformations) == 0
    assert 'masses.deformations' in riplpy.missing_databases(str(tmp_path))


def test_missing_databases_ignores_models_absent_from_ripl3(monkeypatch, tmp_path):
    from riplpy import densities, fission, gamma
    from riplpy.db import Database

    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    for name in riplpy.sections:
        monkeypatch.setattr(getattr(riplpy, name), 'db', _DbAccessor())
    densities.db.bsk14_comb = Database()
    densities.db.bsfg = Database()
    fission.db.empire_barriers = Database()
    gamma.db.experiment_systematics_smlo = Database()
    masses.db.ame20 = Database()

    assert riplpy.missing_databases(directory=str(tmp_path)) == ['densities.bsfg']


def test_resolves_legacy_density_and_fission_filenames(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    density = tmp_path / 'densities' / 'level-densities-egsm.dat'
    barrier = tmp_path / 'fission' / 'empirical-barriers.dat'
    density.parent.mkdir()
    barrier.parent.mkdir()
    density.touch()
    barrier.touch()

    assert config.resolve_data_file_path('densities_egsm', str(tmp_path)) == str(density)
    assert config.resolve_data_file_path(
        'fission_barriers_empirical', str(tmp_path)
    ) == str(barrier)


def test_ripl3_optical_paths_resolve_native_flat_filenames(tmp_path, monkeypatch):
    from riplpy.optical import config as optical_config

    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    optical = tmp_path / 'optical'
    optical.mkdir()
    expected = {
        'parameters': 'om-parameter-u.dat',
        'index': 'omp-index-RIPL-ID.txt',
        'index_by_z': 'omp-index-ordered-by-Z.txt',
        'deformations': 'om-deformations.dat',
        'references': 'references-RIPL-ID.txt',
    }
    for name in expected.values():
        (optical / name).touch()

    for key, filename in expected.items():
        relative = optical_config.get_data_file_path(key, str(tmp_path))
        assert relative == f'optical/{filename}'
        assert (tmp_path / relative).is_file()


def test_ripl3_gdr_loader_finds_official_errors_filename(tmp_path, monkeypatch):
    from riplpy.gamma import exp

    monkeypatch.setattr(config, '_ripl_version_override', None)
    root = tmp_path / 'ripl3'
    gamma_dir = root / 'gamma'
    gamma_dir.mkdir(parents=True)
    resonance = root / 'resonances' / 'resonances0.dat'
    resonance.parent.mkdir()
    resonance.touch()
    path = gamma_dir / 'gdr-parameters&errors-exp-SLO.dat'
    fmt = lambda x: f'{x:8.3f}' if x is not None else ' ' * 8
    values = (21.72, 9.08, .441, None, None, None, .441)
    errors = (.10, .16, .008, None, None, None, .008)
    first = f'{5:4d}{10:4d} B  5a  ' + ''.join(fmt(x) for x in values) + '  8.5 - 24.9  1987AHS'
    second = ' ' * 16 + ''.join(fmt(x) for x in errors)
    path.write_text(
        '# FORMAT(2I4,1X,A2,A3,2X,7F8.3,A22,/,16X,7F8.3)\n'
        + first + '\n' + second + '\n', encoding='utf-8'
    )

    db = exp.load_slo(directory=str(root), errors=True)
    entry = next(iter(db.data.values()))
    assert db.errors_layout and db.legacy_errors_layout
    assert (entry.Er1, entry.dEr1) == (21.72, .10)


def test_resolves_legacy_data_directory(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    legacy = tmp_path / 'gamma' / 'gamma-strength-micro'
    legacy.mkdir(parents=True)

    assert config.resolve_data_dir('gamma_gsf', str(tmp_path)) == str(legacy)

    element_file = legacy / 'z026.dat'
    element_file.touch()
    assert config.resolve_data_file_path(
        'gsf_data', str(tmp_path), Z=26, A=56
    ) == str(element_file)


def test_ripl3_hfb_resolves_official_density_directory(tmp_path, monkeypatch):
    monkeypatch.setattr(config, '_ripl_version_override', 'ripl3')
    native = tmp_path / 'densities' / 'level-densities-hfb'
    working_copy = tmp_path / 'densities' / 'total' / native.name
    working_copy.mkdir(parents=True)
    assert config.resolve_data_dir('densities_hfb', tmp_path) == str(working_copy)
    native.mkdir()
    assert config.resolve_data_dir('densities_hfb', tmp_path) == str(native)


def test_ripl3_egsm_reader_accepts_legacy_eleven_column_rows(tmp_path):
    path = tmp_path / 'level-densities-egsm.dat'
    path.write_text(
        '# Legacy RIPL-3 EGSM row\n'
        '   9  20 F   0.5  6.601   0.16000E+03   0.40000E+02 '
        '  0.14940E+01  0.1279  1.8513  0.0956\n',
        encoding='utf-8',
    )

    row = next(iter(egsm.read_ascii_file(str(path)).values()))
    assert (row['Io'], row['Bn'], row['Do'], row['Derr']) == (
        0.5, 6.601, 160.0, 40.0
    )
    assert (row['Def'], row['Dcalc'], row['a_sys'], row['a_ratio']) == (
        None, None, None, None
    )


def test_ripl3_egsm_round_trip_keeps_legacy_optional_fields_absent(tmp_path):
    source = tmp_path / 'level-densities-egsm.dat'
    source.write_text(
        '# RIPL-3 EGSM row\n'
        '   9  20 F   0.5  6.601   0.16000E+03   0.40000E+02 '
        '  0.14940E+01  0.1279  1.8513  0.0956\n',
        encoding='utf-8',
    )
    db = egsm.load(file_path=str(source))
    output = tmp_path / 'saved' / 'level-densities-egsm.dat'
    output.parent.mkdir()
    db.save(str(output))

    assert 'RIPL-3' in output.read_text(encoding='utf-8').splitlines()[0]
    restored = next(iter(egsm.read_ascii_file(str(output)).values()))
    assert (restored['Def'], restored['Dcalc'], restored['a_sys'],
            restored['a_ratio']) == (None, None, None, None)


def test_ripl3_resonance_reader_converts_units(tmp_path):
    path = tmp_path / 'resonances0.dat'
    path.write_text(
        '# legacy resonance data\n'
        ' 11 Na  23  1.5   6.960  1.00E+02  2.00E+01   0.25  0.15  1600.  400. *07I\n',
        encoding='utf-8',
    )
    row = next(iter(pwave.read_ascii_file(str(path)).values()))
    assert (row['L'], row['Io'], row['Bn']) == (0, 1.5, 6.96)
    assert (row['D'], row['Derr']) == (100000.0, 20000.0)
    assert (row['Str'], row['Serr']) == (0.25, 0.15)
    assert (row['Gam'], row['Gerr']) == (1.6, 0.4)
    assert row['reference'] == '07I'
    assert row['estimated_from_D1'] is True


def test_ripl3_pwave_reads_decimal_comma_in_strength(tmp_path):
    path = tmp_path / 'resonances1.dat'
    path.write_text(
        ' 50 Sn 117   .5   9.327  3.10E-02  3.00E-03   2,9   0.3    136     7  06M\n',
        encoding='utf-8',
    )
    entry = next(iter(pwave.load(file_path=str(path)).data.values()))
    assert (entry.n.Z, entry.n.A, entry.Str, entry.Serr) == (50, 117, 2.9, .3)


def test_ripl3_swave_save_uses_legacy_format_and_keeps_reference(tmp_path):
    root = tmp_path / 'ripl3'
    path = root / 'resonances' / 'resonances0.dat'
    path.parent.mkdir(parents=True)
    path.write_text(
        '# RIPL-3 s-wave row\n'
        ' 11 Na  23  1.5   6.960  1.00E+02  2.00E+01   0.25  0.15 '
        ' 1600  400 *07I\n', encoding='utf-8'
    )
    db = swave.load(directory=str(root))

    saved = tmp_path / 'copy.dat'
    db.filter(Z=11).save(saved)
    again = swave.load(file_path=saved)
    from riplpy.collections import Nuclide
    entry = again.get(Nuclide(Z=11, A=23))
    assert entry.reference == '07I'
    assert entry.estimated_from_D1 is True
    assert entry.D == pytest.approx(100000)
    assert entry.Gam == pytest.approx(1.6)
    assert again.data == db.data
    written = saved.read_text().splitlines()[1]
    assert pwave._RIPL3_READER.read(written)[9] == 1600.0


def test_ripl3_swave_save_preserves_strength_above_one(tmp_path):
    path = tmp_path / 'resonances0.dat'
    path.write_text(
        ' 13 Al  27  2.5   7.725  5.50E+01  6.00E+00   2.30  1.30  1600  400  07I\n',
        encoding='utf-8',
    )
    db = swave.load(file_path=str(path))
    output = tmp_path / 'saved' / path.name
    output.parent.mkdir()
    db.save(str(output))
    assert swave.load(file_path=str(output)).data == db.data


def test_ripl3_pwave_database_retains_duplicate_nuclide_rows(tmp_path):
    root = tmp_path / 'ripl3'
    path = root / 'resonances' / 'resonances1.dat'
    path.parent.mkdir(parents=True)
    # The legacy source has two Z=20, A=40 records; its first record carries
    # an inconsistent element symbol (Ar) and must not erase the Ca record.
    path.write_text(
        '# RIPL-3 p-wave rows\n'
        ' 20 Ar  40   .0   6.100  1.60E+01  3.00E+00   0.44  0.08              07I\n'
        ' 20 Ca  40   .0   8.363  1.60E+01  1.00E+00   0.32  0.05   360    90  06M\n',
        encoding='utf-8',
    )
    db = pwave.load(directory=str(root))
    from riplpy.collections import Nuclide
    ca40 = Nuclide(Z=20, A=40)
    assert len(db.data) == 1
    assert len(db.get_fits(ca40)) == 2
    assert [entry.sym for entry in db.get_fits(ca40)] == ['Ar', 'Ca']
    assert db.get_fits(ca40)[1].Gam == pytest.approx(.36)
    assert db.data[ca40].sym == 'Ca'

    # Saving to the current format must retain every source row even though
    # the legacy convenience mapping exposes the final row for this nuclide.
    saved = tmp_path / 'resonances1-ripl4.dat'
    db.save(saved, format='ripl4')
    reloaded = pwave.load(file_path=str(saved))
    assert len(reloaded.get_fits(ca40)) == 2
    assert [entry.sym for entry in reloaded.get_fits(ca40)] == ['Ar', 'Ca']

    legacy_saved = tmp_path / 'legacy-copy.dat'
    db.filter(Z=20).save(legacy_saved)
    legacy_reloaded = pwave.load(file_path=legacy_saved)
    assert len(legacy_reloaded.get_fits(ca40)) == 2
    assert [entry.reference for entry in legacy_reloaded.get_fits(ca40)] == [
        '07I', '06M'
    ]
    assert legacy_reloaded.get_fits(ca40)[1].Gam == pytest.approx(.36)
    legacy_row = legacy_saved.read_text().splitlines()[2]
    formatted = pwave._RIPL3_READER.read(legacy_row)
    assert formatted[9:11] == [360.0, 90.0]
    assert formatted[-1].strip() == '06M'


def test_ripl3_empirical_barrier_reader_preserves_legacy_columns(tmp_path):
    path = tmp_path / 'empirical-barriers.dat'
    path.write_text(
        '# RIPL-3\n  80 196 Hg    S    16.9\n', encoding='utf-8'
    )
    row = next(iter(empirical._read_ripl3_file(str(path)).values()))
    assert (row['s'], row['syma'], row['Va']) == ('Hg', 'S', 16.9)
    assert row['hwa'] is None


def test_ripl3_empirical_reader_detects_legacy_header_with_custom_name(tmp_path):
    path = tmp_path / 'barriers-copy.dat'
    path.write_text(
        '# Z A s Syma Ea hwa Symb Eb hwb Deltaf [MeV]\n'
        ' 90 230 Th S 6.10 0.90 MA 6.80 0.60 0.832\n',
        encoding='utf-8',
    )

    row = next(iter(empirical.read_ascii_file(str(path)).values()))
    assert row['Deltaf'] == pytest.approx(0.832)
    assert (row['hwa'], row['symb'], row['Vb'], row['hwb']) == (
        0.9, 'MA', 6.8, 0.6
    )


def test_ripl3_empirical_barrier_round_trip_keeps_deltaf(tmp_path):
    source = tmp_path / 'empirical-barriers.dat'
    source.write_text(
        '# RIPL-3 double-humped record\n'
        ' 90 230 Th S 6.10 0.90 MA 6.80 0.60 0.832\n',
        encoding='utf-8',
    )

    db = empirical.load(file_path=str(source))
    from riplpy.collections import Nuclide
    entry = db.get(Nuclide(Z=90, A=230))
    assert (entry.hwa, entry.symb, entry.Vb, entry.hwb, entry.Deltaf) == (
        0.9, 'MA', 6.8, 0.6, 0.832
    )

    saved = tmp_path / 'saved' / 'empirical-barriers.dat'
    saved.parent.mkdir()
    db.save(str(saved))
    again = empirical.load(file_path=str(saved))
    restored = again.get(Nuclide(Z=90, A=230))
    assert restored.Deltaf == pytest.approx(0.832)
    assert (restored.hwa, restored.symb, restored.Vb, restored.hwb) == (
        0.9, 'MA', 6.8, 0.6
    )


def test_ripl3_extended_barriers_keep_three_hump_markers_and_fields(tmp_path):
    source = tmp_path / 'empirical-barriers-new.dat'
    source.write_text(
        '# RIPL-3 extended records\n'
        '* 90 233 Th S 5.82 .3 1.00 MA 6.35 .1 1.30 6.45 .2 1.30\n'
        ' 90 230 Th S 6.10 .3 .95 .05 MA 6.80 .2 .70 .10\n',
        encoding='utf-8',
    )

    db = empirical_new.load(file_path=str(source))
    from riplpy.collections import Nuclide
    three_hump = db.get(Nuclide(Z=90, A=233))
    assert three_hump.three_humped is True
    assert (three_hump.Vc, three_hump.dVc, three_hump.hwc) == (6.45, .2, 1.3)
    two_hump = db.get(Nuclide(Z=90, A=230))
    assert two_hump.three_humped is False
    assert (two_hump.dwa, two_hump.dwb) == (.05, .10)

    saved = tmp_path / 'saved' / 'custom-barriers.dat'
    saved.parent.mkdir()
    db.save(str(saved))
    again = empirical_new.load(file_path=str(saved))
    restored = again.get(Nuclide(Z=90, A=233))
    assert restored.three_humped is True
    assert (restored.Vc, restored.dVc, restored.hwc) == (6.45, .2, 1.3)


def test_ripl3_extended_reader_detects_custom_filename(tmp_path):
    path = tmp_path / 'barriers-extended-copy.dat'
    path.write_text(
        '# The tabulation is given for fissioning nuclei (those marked * are 3H)\n'
        '* 90 233 Th S 5.82 .3 1.00 MA 6.35 .1 1.30 6.45 .2 1.30\n',
        encoding='utf-8',
    )

    row = next(iter(empirical.read_ascii_file(str(path)).values()))
    assert row['three_humped'] is True
    assert (row['Vc'], row['dVc'], row['hwc']) == (6.45, .2, 1.3)


def test_ripl3_gdr_errors_records_keep_all_legacy_fields(tmp_path):
    path = tmp_path / 'gdr-parameters-exp-SLO.dat'
    values = (21.72, 9.08, 0.441, None, None, None, 0.441)
    errors = (0.10, 0.16, 0.008, None, None, None, 0.008)
    fmt = lambda x: f'{x:8.3f}' if x is not None else ' ' * 8
    first = f'{5:4d}{10:4d} B  5a  ' + ''.join(fmt(x) for x in values) + '  8.5 - 24.9  1987AHS'
    second = ' ' * 16 + ''.join(fmt(x) for x in errors)
    path.write_text(
        '# FORMAT(2I4,1X,A2,A3,2X,7F8.3,A22,/,16X,7F8.3)\n'
        + first + '\n' + second + '\n', encoding='utf-8'
    )
    records = exp.read_errors_records(str(path))
    assert len(records) == 1
    assert records[0]['n'].Z == 5 and records[0]['n'].A == 10
    assert (records[0]['Er1'], records[0]['Wr1'], records[0]['Sr1']) == (21.72, 9.08, .441)
    assert records[0]['CSp1'] is None
    assert records[0]['dSr'] == .008

    for db_type in (exp.SLO_Database, exp.SMLO_Database):
        db = db_type()
        db.load(str(path))
        assert db.errors_layout and db.legacy_errors_layout
        output = tmp_path / f'{db_type.__name__}-roundtrip.dat'
        db.save(str(output))
        # The file's own header line is kept.
        assert output.read_text(encoding='utf-8').splitlines()[0] == '# FORMAT(2I4,1X,A2,A3,2X,7F8.3,A22,/,16X,7F8.3)'

        restored = db_type()
        restored.load(str(output))
        entry = next(iter(restored.data.values()))
        assert restored.legacy_errors_layout
        assert (entry.Er1, entry.Wr1, entry.Sr1, entry.Sr) == (
            21.72, 9.08, .441, .441
        )
        assert (entry.CSp1, entry.dCSp1, entry.dSr) == (None, None, .008)


def test_ripl3_gdr_public_loader_finds_legacy_filename(tmp_path):
    root = tmp_path / 'ripl3'
    gamma = root / 'gamma'
    gamma.mkdir(parents=True)
    path = gamma / 'gdr-parameters-exp-SLO.dat'
    fmt = lambda x: f'{x:8.3f}' if x is not None else ' ' * 8
    values = (21.72, 9.08, .441, None, None, None, .441)
    errors = (.10, .16, .008, None, None, None, .008)
    first = f'{5:4d}{10:4d} B  5a  ' + ''.join(fmt(x) for x in values) + '  8.5 - 24.9  1987AHS'
    second = ' ' * 16 + ''.join(fmt(x) for x in errors)
    path.write_text(
        '# FORMAT(2I4,1X,A2,A3,2X,7F8.3,A22,/,16X,7F8.3)\n'
        + first + '\n' + second + '\n', encoding='utf-8'
    )
    db = exp.load_slo(directory=str(root))
    entry = next(iter(db.data.values()))
    assert db.errors_layout
    assert entry.Er1 == 21.72 and entry.dEr1 == .10


def test_explicit_load_directory_clears_previous_version_override(tmp_path):
    r3 = tmp_path / 'r3'
    r4 = tmp_path / 'r4'
    (r3 / 'resonances').mkdir(parents=True)
    (r4 / 'resonances').mkdir(parents=True)
    (r3 / 'resonances' / 'resonances0.dat').write_text('', encoding='utf-8')
    (r4 / 'resonances' / 'resonances_L0.dat').write_text('', encoding='utf-8')
    from riplpy import config
    config.set_version('ripl3')
    config.set_version('auto')
    assert config.get_version(str(r3)) == 'ripl3'
    assert config.get_version(str(r4)) == 'ripl4'


def test_ripl3_hfb2007_paths_load_without_ripl4_columns(tmp_path):
    root = tmp_path / 'ripl3'
    table = root / 'fission' / 'HFB2007' / 'z090.tab'
    table.parent.mkdir(parents=True)
    table.write_text(
        ' 90 221  98   -1693.805\n'
        '     0.136     0.000     0.084     0.000\n'
        '     0.161     0.000     0.108     0.452\n',
        encoding='utf-8',
    )
    db = hfbpath.load_hfb2007(directory=str(root), Z=90)
    entry = db.data[next(iter(db.data))]
    assert entry.n.A == 221 and entry.Egs == -1693.805
    assert entry.nbeta == 2
    assert entry.beta20 == [.136, .161]
    assert entry.dE == [0.0, .452]
    assert entry.MI == [None, None] and entry.idx == [None, None]


def test_ripl3_fission_saddle_density_header_and_path(tmp_path):
    root = tmp_path / 'ripl3'
    marker = root / 'resonances' / 'resonances0.dat'
    marker.parent.mkdir(parents=True)
    marker.write_text('# legacy marker\n', encoding='utf-8')
    path = root / 'fission' / 'leveldensities' / 'Max1' / 'z090'
    path.parent.mkdir(parents=True)
    path.write_text(
        ' *  Z= 90 A=221: Positive-Parity Spin-dependent Level Density '
        '[MeV-1] for TH221 B= 4.83 hw= 0.62 b2= 0.385 b3= 0.000 b4= 0.177  *\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=01/2 J=03/2\n'
        ' 0.25 0.112 6.00E+00 4.93E+01 6.69E+02 0.00E+00 2.67E+00\n',
        encoding='utf-8',
    )
    db = nld_fis.load_element(90, 'Max1', directory=str(root))
    entry = db.data[next(iter(db.data))]
    assert entry.n.A == 221
    assert entry.positive_parity.B == 4.83
    assert entry.positive_parity.hw == .62
    assert entry.positive_parity.b30 == 0.0
    assert entry.positive_parity.rho_J == [[0.0, 2.67]]


def test_ripl3_gamma_strength_loader_selects_isotope_from_element_file(tmp_path):
    root = tmp_path / 'ripl3'
    data_dir = root / 'gamma' / 'gamma-strength-micro'
    data_dir.mkdir(parents=True)
    (data_dir / 'z026.dat').write_text(
        ' Z= 26 A=  49 Fe\n'
        '  U[MeV]  fE1[mb/MeV]\n'
        '    0.100   1.091E-05\n'
        ' Z= 26 A=  56 Fe\n'
        '  U[MeV]  fE1[mb/MeV]\n'
        '    0.200   2.000E-05\n',
        encoding='utf-8',
    )
    from riplpy.collections import Nuclide
    requested = Nuclide(Z=26, A=56)
    db = gsf.load_nucleus(requested, directory=str(root))
    assert list(db.data) == [requested]
    assert db.data[requested]['U'] == [.2]
    assert db.data[requested]['fE1'] == [2e-5]


def test_shell_correction_mk_path_matches_release_filename(tmp_path):
    root = tmp_path / 'ripl3'
    densities = root / 'densities'
    densities.mkdir(parents=True)
    (densities / 'shellmengoninakajima.dat').write_text(
        ' ' * 9 + f'{8:3d}' + ' ' * 9 + f'{8:3d}' + ' ' + f'{-5.253:8.3f}' + '\n',
        encoding='utf-8',
    )
    db = shell_corr.load_mk(directory=str(root))
    assert len(db.data) == 1
    entry = next(iter(db.data.values()))
    assert (entry.n.Z, entry.n.A) == (8, 16)


def test_optical_paths_share_ripl_root_catalog():
    from riplpy import config
    from riplpy.optical import config as optical_config
    for optical_key, central_key in (
        ('parameters', 'om_parameter_u'),
        ('index', 'om_index'),
        ('index_by_z', 'om_index_by_z'),
        ('references', 'om_references'),
        ('deformations', 'om_deformations'),
    ):
        assert optical_config.get_data_file_path(optical_key) == config.DATA_FILES[central_key]


def test_ripl3_original_experimental_gdr_keeps_repeated_fits(tmp_path, monkeypatch):
    root = tmp_path / 'ripl3'
    gamma_dir = root / 'gamma'
    gamma_dir.mkdir(parents=True)
    source = gamma_dir / 'gdr-parameters-exp.dat'
    source.write_text(
        '# legacy GDR parameters\n'
        '   6  12 C   1  2  22.60    6.3   1.90  26.50    2.6   8.60  95Li1\n'
        '  23  51 V   2  2  17.93   53.3   3.62  20.95   40.7   7.15  74Ve1\n'
        '  23  51 V   2  2  17.86   58.8   4.42  21.22   28.8   5.10  62Fu1\n',
        encoding='utf-8',
    )
    db = legacy_exp.load(directory=str(root))
    from riplpy.collections import Nuclide
    v51 = Nuclide(Z=23, A=51)
    assert len(db.data) == 2
    fits = db.get_fits(v51)
    assert len(fits) == 2
    assert (fits[0].E1, fits[0].CS1, fits[0].W1) == (17.93, 53.3, 3.62)
    assert fits[1].reference == '62Fu1'
    assert len(db.filter(Z=23).get_fits(v51)) == 2
    assert len(db.filter_by_range('A', min_val=51).get_fits(v51)) == 2
    import riplpy
    monkeypatch.setattr(riplpy.gamma.db, 'legacy_experimental_gdr', db, raising=False)
    api_entry = riplpy.get_gdr(v51, model=riplpy.Models.Gdr.LEGACY_EXP)
    assert (api_entry.E1, api_entry.CS1, api_entry.W1) == (17.93, 53.3, 3.62)
    out = tmp_path / 'roundtrip.dat'
    db.save(str(out))
    again = legacy_exp.load(file_path=str(out))
    assert len(again.get_fits(v51)) == 2
    assert again.get_fits(v51)[1].E2 == pytest.approx(21.22)


def test_failed_save_leaves_the_existing_file_unchanged(tmp_path):
    """A value that cannot be written used to leave half a table behind."""
    from riplpy.masses import ame20
    table = ame20.Database()
    for A in (54, 56):
        nucleus = riplpy.Nuclide(Z=26, A=A)
        table.insert(nucleus, ame20.Entry(n=nucleus, flag=2, Mexp=-60.6, Err=0.1))
    path = tmp_path / 'saved.dat'
    table.save(path)
    before = path.read_text()
    assert len(before.splitlines()) > 2
    table.get(riplpy.Nuclide(Z=26, A=56)).Mexp = 'abc'
    with pytest.raises((TypeError, ValueError)):
        table.save(path)
    assert path.read_text() == before
