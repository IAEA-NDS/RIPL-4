"""Command-line entry points for library discovery and queries."""

import argparse
from importlib.resources import files
import json
import os
from pathlib import Path
import sys

from . import __version__
from .agent_tools import RiplTools, TOOL_SCHEMA_FORMATS
from .library import QueryError, RiplLibrary, dataset_catalog


def _json_result(result):
    try:
        return json.dumps(result, allow_nan=False)
    except ValueError as exc:
        raise QueryError('invalid_source_value', 'Source contains a value that cannot be represented in JSON.') from exc


def _table_result(page):
    """Render one query page for a terminal."""
    records = page['records']
    if not records or page.get('status') == 'empty_slice':
        return 'No records in this selection.'
    columns = list(dict.fromkeys(name for record in records for name in record))
    labels = [f"{name} [{page['units'][name]}]" if name in page['units'] else name for name in columns]
    rows = []
    for record in records:
        row = []
        for name in columns:
            value = record.get(name)
            if name == 'n' and isinstance(value, dict) and {'A', 'symbol'} <= value.keys():
                cell = f"{value['A']}{value['symbol']}"
            else:
                cell = '—' if value is None else _json_result(value) if isinstance(value, (dict, list)) else str(value)
            row.append(cell if len(cell) <= 48 else cell[:47] + '…')
        rows.append(row)
    widths = [max(map(len, column)) for column in zip(labels, *rows)]
    lines = ['  '.join(cell.ljust(width) for cell, width in zip(row, widths)).rstrip()
             for row in [labels, ['-' * width for width in widths], *rows]]
    source = page['source']
    filename = source['file'] + (f" / {source['member']}" if 'member' in source else '')
    lines.append(f"{source['release']} · {source['dataset']} · {filename}")
    if page['next_offset'] is not None:
        lines.append(f"Next page: --offset {page['next_offset']}")
    return '\n'.join(lines)


def _installation_arguments(parser, default=None):
    parser.add_argument('--path', default=default, help='RIPL installation directory')
    parser.add_argument('--release', choices=('auto', 'ripl3', 'ripl4'),
                        default='auto' if default is None else default)


def main(argv=None):
    """Run one command and return its exit status."""
    try:
        status = _run(argv)
        print(end='', flush=True)
        return status
    except BrokenPipeError:
        # The reader, such as head, closed the pipe. Discard what is still
        # buffered, or Python reports the error again when it exits.
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 1


def _run(argv):
    parser = argparse.ArgumentParser(prog='riplpy')
    parser.add_argument('--version', action='version', version=__version__)
    _installation_arguments(parser)
    commands = parser.add_subparsers(dest='command', required=True)
    doctor = commands.add_parser('doctor', help='Check release detection and local dataset availability')
    verify_files = commands.add_parser('verify', help='Compare all data files with the published RIPL files')
    catalog = commands.add_parser('catalog', help='List known datasets')
    catalog.add_argument('--section')
    describe = commands.add_parser('describe', help='Describe a dataset')
    describe.add_argument('dataset')
    query = commands.add_parser('query', help='Query one page of records')
    query.add_argument('dataset')
    query.add_argument('--z', type=int, dest='Z')
    query.add_argument('--a', type=int, dest='A')
    query.add_argument('--nuclide', help='Isotope name such as Ge-68 or a numeric ZA code')
    query.add_argument('--identifier', type=int)
    query.add_argument('--field', action='append', dest='fields')
    query.add_argument('--energy', type=float, nargs=2, metavar=('MIN', 'MAX'))
    query.add_argument('--parity', choices=('positive', 'negative'))
    query.add_argument('--spin', help='Source spin label, for example 2 or 3/2')
    output = query.add_mutually_exclusive_group()
    output.add_argument('--format', dest='output_format', choices=('json', 'jsonl', 'table'), default='json')
    output.add_argument('--jsonl', dest='output_format', action='store_const', const='jsonl',
                        help='Stream one record with provenance per line')
    query.add_argument('--manifest-out', type=Path, help='Save this page’s replay manifest to a JSON file')
    query.add_argument('--limit', type=int, default=50)
    query.add_argument('--offset', type=int, default=0)
    query.add_argument('--expected-sha256')
    query.add_argument('--primary-fit', dest='all_fits', action='store_false')
    compare = commands.add_parser('compare', help='Look up independently cited records in two datasets')
    compare.add_argument('dataset')
    compare.add_argument('other_dataset')
    compare.add_argument('--z', type=int, dest='Z')
    compare.add_argument('--a', type=int, dest='A')
    compare.add_argument('--nuclide', help='Isotope name such as Ge-68 or a numeric ZA code')
    compare.add_argument('--field', action='append', dest='fields')
    compare.add_argument('--other-field', action='append', dest='other_fields')
    compare.add_argument('--other-path')
    compare.add_argument('--other-release', choices=('auto', 'ripl3', 'ripl4'), default='auto')
    chain = commands.add_parser('compare-chain', help='Compare and cite atomic mass excess across an isotope chain')
    chain.add_argument('left_dataset')
    chain.add_argument('right_dataset')
    chain.add_argument('--element', required=True, help='Element symbol, name, or proton number')
    chain.add_argument('--left-field', default='Mth')
    chain.add_argument('--right-field', default='Mth')
    chain.add_argument('--other-path', type=Path)
    chain.add_argument('--other-release', choices=('auto', 'ripl3', 'ripl4'), default='auto')
    chain.add_argument('--reference', dest='reference_dataset')
    chain.add_argument('--reference-field', default='Mexp')
    chain.add_argument('--reference-path', type=Path)
    chain.add_argument('--reference-release', choices=('auto', 'ripl3', 'ripl4'), default='auto')
    chain.add_argument('--bundle', type=Path, help='Write tables, figure, and provenance to a new directory')
    chain.add_argument('--ro-crate', action='store_true', help='Include Process Run RO-Crate metadata')
    bundle = commands.add_parser('bundle', help='Verify a saved analysis bundle')
    verify = bundle.add_subparsers(dest='bundle_action', required=True).add_parser('verify')
    verify.add_argument('directory', type=Path)
    verify.add_argument('--source', action='append', required=True, metavar='RELEASE=PATH',
                        help='Map a release or input role to its installed source directory')
    replay = commands.add_parser('replay', help='Run a saved query manifest against its original source')
    replay.add_argument('manifest', type=Path)
    commands.add_parser('schema', help='Emit the static dataset schema without opening data')
    skill = commands.add_parser('skill', help='Print or export the portable Agent Skill')
    export = skill.add_subparsers(dest='skill_action').add_parser('export', help='Copy the skill into a directory')
    export.add_argument('directory', type=Path)
    schemas = commands.add_parser('tool-schemas', help='Emit function-calling schemas without opening data')
    schemas.add_argument('--format', choices=(*TOOL_SCHEMA_FORMATS, 'contract'), default='portable')
    schemas.add_argument('--legacy-tool-names', action='store_true',
                         help='Emit the original names instead of the qualified ripl_ names')
    for command_parser in (doctor, verify_files, catalog, describe, query, compare, chain, replay):
        _installation_arguments(command_parser, argparse.SUPPRESS)
    args = vars(parser.parse_args(argv))
    command, path, release = (args.pop(name) for name in ('command', 'path', 'release'))
    try:
        if command == 'tool-schemas':
            result = (RiplTools.contract() if args['format'] == 'contract' else
                      RiplTools.definitions(args['format'], legacy_names=args['legacy_tool_names']))
        elif command == 'schema':
            result = dataset_catalog()
        elif command == 'skill':
            text = files('riplpy').joinpath('skills/ripl-research/SKILL.md').read_text(encoding='utf-8')
            if args['skill_action'] == 'export':
                skill_path = args['directory'] / 'ripl-research' / 'SKILL.md'
                try:
                    skill_path.parent.mkdir(parents=True, exist_ok=True)
                    with skill_path.open('x', encoding='utf-8') as destination:
                        destination.write(text)
                except FileExistsError as exc:
                    raise QueryError('output_exists', f'An installed skill already exists at {skill_path}.') from exc
                except OSError as exc:
                    raise QueryError('output_unwritable', f'Could not write skill to {skill_path}.') from exc
                print(skill_path)
            else:
                print(text, end='')
            return 0
        elif command == 'bundle':
            from .analysis import AnalysisBundle

            sources = {}
            for source in args['source']:
                name, separator, source_path = source.partition('=')
                if not separator or not source_path or name in sources or name not in (
                        'ripl3', 'ripl4', 'left', 'right', 'reference'):
                    raise QueryError('invalid_arguments', 'Use one --source RELEASE=PATH or ROLE=PATH per input.')
                sources[name] = source_path
            result = AnalysisBundle(args['directory']).verify(sources)
        else:
            library = RiplLibrary.open(path, version=release)
            if command == 'doctor':
                from collections import Counter

                result = {'release': library.release, 'path': str(library.path),
                          'dataset_counts': dict(Counter(
                              entry['status'] for entry in library.list_datasets()))}
            elif command == 'verify':
                result = library.verify()
                print(_json_result(result))
                return 0 if result['ok'] else 1
            elif command == 'catalog':
                result = library.list_datasets(**args)
            elif command == 'describe':
                result = library.describe_dataset(**args)
            elif command == 'compare':
                other_path = args.pop('other_path')
                other_release = args.pop('other_release')
                other = (RiplLibrary.open(other_path or library.path, other_release)
                         if other_path or other_release != 'auto' else None)
                result = library.compare_records(other=other, **args)
            elif command == 'compare-chain':
                from .analysis import compare_chain

                bundle_path, ro_crate = args.pop('bundle'), args.pop('ro_crate')
                if ro_crate and bundle_path is None:
                    raise QueryError('invalid_arguments', '--ro-crate requires --bundle.')
                other_path, other_release = args.pop('other_path'), args.pop('other_release')
                reference_path, reference_release = args.pop('reference_path'), args.pop('reference_release')
                other = (RiplLibrary.open(other_path or library.path, other_release)
                         if other_path or other_release != 'auto' else None)
                reference = (RiplLibrary.open(reference_path or library.path, reference_release)
                             if reference_path or reference_release != 'auto' else None)
                if args['element'].isascii() and args['element'].isdecimal():
                    args['element'] = int(args['element'])
                comparison = compare_chain(library, other_library=other, reference_library=reference, **args)
                if bundle_path is None:
                    result = comparison.as_dict()
                else:
                    output = comparison.write_bundle(bundle_path, ro_crate=ro_crate)
                    result = {'bundle': str(output), 'summary': comparison.summary,
                              **({'warnings': comparison.warnings} if comparison.warnings else {})}
            elif command == 'replay':
                try:
                    manifest = json.loads(args['manifest'].read_text(encoding='utf-8'))
                except (OSError, ValueError) as exc:
                    raise QueryError('invalid_manifest', 'Could not read the query manifest.') from exc
                result = library.replay(manifest)
            else:
                output_format = args.pop('output_format')
                manifest_out = args.pop('manifest_out')
                if output_format == 'jsonl':
                    if manifest_out is not None:
                        raise QueryError('invalid_arguments', 'Use --manifest-out with a single JSON or table page.')
                    for page in library.iter_pages(**args):
                        citation = page['citation']
                        locator = citation['locator']
                        for record, record_locator in zip(page['records'], locator['records'], strict=True):
                            print(_json_result({
                                'schema_version': page['schema_version'],
                                'record': record, 'source': page['source'], 'units': page['units'],
                                'citation': {**citation, 'locator': {**locator, 'records': [record_locator]}},
                                **{key: page[key] for key in ('axes', 'status', 'warnings') if key in page},
                            }))
                    return 0
                result = library.query(**args)
                if manifest_out is not None:
                    try:
                        with manifest_out.open('x', encoding='utf-8') as destination:
                            destination.write(_json_result(result['manifest']) + '\n')
                    except FileExistsError as exc:
                        raise QueryError('output_exists', f'A file already exists at {manifest_out}.') from exc
                    except OSError as exc:
                        raise QueryError('output_unwritable', f'Could not write manifest to {manifest_out}.') from exc
                if output_format == 'table':
                    print(_table_result(result))
                    return 0
        print(_json_result(result))
        return 0
    except QueryError as exc:
        print(json.dumps({'error': {'code': exc.code, 'message': str(exc)}}), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
