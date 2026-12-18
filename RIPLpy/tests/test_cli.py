"""Human-readable CLI output and portable documentation asset tests."""

import json
from pathlib import Path
import subprocess
import sys

from riplpy.cli import main
from tests.test_library import libraries


def test_query_table_with_installation_flags_after_subcommand(libraries, tmp_path, capsys):
    old, _ = libraries
    manifest = tmp_path / 'query.json'
    assert main(['query', 'resonances.swave', '--path', str(old.path), '--release', 'ripl3',
                 '--nuclide', '27Al', '--field', 'D', '--format', 'table',
                 '--manifest-out', str(manifest)]) == 0
    output = capsys.readouterr()
    assert output.err == ''
    assert 'D [eV]' in output.out
    assert '27Al' in output.out
    assert 'resonances/resonances0.dat' in output.out
    saved = json.loads(manifest.read_text())
    assert old.replay(saved)['records'][0]['D'] == 55000
    assert main(['replay', str(manifest), '--path', str(old.path)]) == 0
    assert json.loads(capsys.readouterr().out)['manifest'] == saved


def test_skill_export_uses_the_packaged_directory_name(tmp_path, capsys):
    assert main(['skill']) == 0
    expected = capsys.readouterr().out
    assert main(['skill', 'export', str(tmp_path)]) == 0
    skill = tmp_path / 'ripl-research' / 'SKILL.md'
    assert skill.read_text() == expected
    assert capsys.readouterr().out.strip() == str(skill)
    assert main(['skill', 'export', str(tmp_path)]) == 1
    assert json.loads(capsys.readouterr().err)['error']['code'] == 'output_exists'


def test_jsonl_preserves_photon_axis_and_empty_slice_status(libraries, capsys):
    _, new = libraries
    source = new.path / 'gamma/d1m/z026_e1'
    source.parent.mkdir(parents=True)
    source.write_text(' Z= 26 A= 56\n E[MeV] U=000MeV\n 1.0 2.0E-8\n')
    assert main(['query', 'gamma.d1m_e1', '--path', str(new.path), '--nuclide', '56Fe',
                 '--field', 'fE1', '--energy', '1.5', '2', '--jsonl']) == 0
    output = json.loads(capsys.readouterr().out)
    assert output['axes']['energy']['quantity'] == 'photon_energy'
    assert output['status'] == 'empty_slice'
    assert output['record']['U'] == []


def _run_module(*args, **kwargs):
    root = Path(__file__).resolve().parents[1]
    return subprocess.Popen([sys.executable, '-m', 'riplpy', *args], cwd=root, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, **kwargs)


def test_package_runs_as_a_module():
    out, err = _run_module('--help').communicate(timeout=60)
    assert out.startswith('usage: riplpy') and err == ''


def test_closed_output_pipe_ends_quietly(libraries):
    """As in: riplpy query ... --format jsonl | head -1"""
    old, _ = libraries
    process = _run_module('query', 'resonances.swave', '--path', str(old.path), '--format', 'jsonl')
    process.stdout.close()
    assert process.stderr.read() == ''
    process.wait(timeout=60)
