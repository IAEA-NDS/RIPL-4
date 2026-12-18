"""Check that the CLI and agent adapters agree with the Python API."""

import json

import pytest

from riplpy.agent_tools import RiplTools, TOOL_CONTRACT_VERSION
from riplpy.cli import main
from riplpy.elements import MAX_Z
from tests.test_library import libraries


@pytest.fixture
def mass_libraries(libraries):
    from riplpy import Nuclide
    from riplpy.masses import ame20, frdm12, frdm95

    old, modern = libraries
    nucleus = Nuclide(Z=13, A=27)
    for library in libraries:
        (library.path / 'masses').mkdir()
    for library, reader, name, mass in (
        (old, frdm95, 'mass-frdm95.dat', -17.0),
        (modern, frdm12, 'mass-frdm12.dat', -17.5),
    ):
        entry = reader.Entry(n=nucleus, flag=0, Mth=mass)
        reader.write_ascii_file(library.path / 'masses' / name, {nucleus: entry})
    measured = ame20.Entry(n=nucleus, flag=2, Mexp=-17.25, Err=0.01)
    ame20.write_ascii_file(modern.path / 'masses' / 'mass-ame20.dat', {nucleus: measured})
    return old, modern


def test_agent_and_cli_match_python_query(libraries, capsys):
    old, _ = libraries
    arguments = {'dataset': 'resonances.swave', 'Z': 13, 'A': 27}
    expected = old.query(**arguments)
    tools = RiplTools(old)
    assert tools.call('ripl_query_records', arguments) == {'result': expected}
    assert tools.call('query_records', arguments) == {'result': expected}
    assert main(['--path', str(old.path), 'query', arguments['dataset'],
                 '--nuclide', '27-Al']) == 0
    assert json.loads(capsys.readouterr().out) == expected
    batch = tools.call('get_records', {
        'dataset': 'resonances.swave', 'nuclides': [{'sym': 'Al', 'N': 14}, ['Al', 28]],
    })['result']
    assert batch[0]['result'] == expected
    assert batch[1]['error']['code'] == 'record_not_found'


@pytest.mark.parametrize('legacy_names', [False, True])
def test_mcp_stdio_matches_python_query(mass_libraries, legacy_names):
    import asyncio
    import os
    import sys

    mcp = pytest.importorskip('mcp')
    from mcp.client.stdio import stdio_client

    old, modern = mass_libraries
    args = {'dataset': 'resonances.swave', 'Z': 13, 'A': 27}
    expected = old.query(**args)
    definitions = RiplTools.definitions('mcp', legacy_names=legacy_names)
    prefix = '' if legacy_names else 'ripl_'

    async def request():
        command = ['-m', 'riplpy.mcp_server', '--path', str(old.path),
                   '--library', f'legacy={old.path}', '--library', f'modern={modern.path}']
        if legacy_names:
            command.append('--legacy-tool-names')
        server = mcp.StdioServerParameters(
            command=sys.executable,
            args=command,
            env={**os.environ, 'RIPL_LOCATION': str(old.path)},
        )
        async with stdio_client(server) as (reader, writer):
            async with mcp.ClientSession(reader, writer) as client:
                await client.initialize()
                tools = await client.list_tools()
                assert [tool.model_dump(by_alias=True, exclude_none=True)
                        for tool in tools.tools] == definitions
                resources = await client.list_resources()
                assert {'riplpy://catalog/schema', 'riplpy://tools/contract',
                        'riplpy://skills/ripl-research'} <= {
                    str(item.uri) for item in resources.resources
                }
                contents = await client.read_resource('riplpy://catalog/schema')
                assert json.loads(contents.contents[0].text)['schema_version'] == '1.0'
                contents = await client.read_resource('riplpy://tools/contract')
                assert json.loads(contents.contents[0].text) == RiplTools.contract()
                contents = await client.read_resource('riplpy://catalog/libraries')
                assert json.loads(contents.contents[0].text) == {
                    'libraries': {'default': 'ripl3', 'legacy': 'ripl3', 'modern': 'ripl4'},
                }
                contents = await client.read_resource('riplpy://catalog/installation')
                assert json.loads(contents.contents[0].text) == {
                    'release': 'ripl3', 'datasets': old.list_datasets(),
                }
                contents = await client.read_resource('riplpy://skills/ripl-research')
                assert contents.contents[0].mimeType == 'text/markdown'
                assert 'name: ripl-research' in contents.contents[0].text

                cases = {
                    'list_libraries': {},
                    'list_datasets': {'section': 'resonances'},
                    'describe_dataset': {'dataset': args['dataset']},
                    'get_records': {'dataset': args['dataset'], 'nuclides': ['Al-27', 'Al-28'],
                                    'library': 'legacy'},
                    'query_records': {'dataset': args['dataset'], 'nuclide': {'Z': 13, 'N': 14},
                                      'library': 'legacy'},
                    'compare_records': {**args, 'other_dataset': args['dataset']},
                    'replay': {'manifest': expected['manifest'], 'library': 'legacy'},
                    'compare_chain': {'left_dataset': 'masses.frdm2012',
                                      'right_dataset': 'masses.frdm1995', 'element': 'Al',
                                      'library': 'modern', 'other_library': 'legacy',
                                      'reference_dataset': 'masses.ame20'},
                }
                dispatcher = RiplTools(old, additional_libraries={'legacy': old, 'modern': modern})
                assert {tool.name for tool in tools.tools} == {prefix + name for name in cases}
                for name, arguments in cases.items():
                    result = await client.call_tool(prefix + name, arguments)
                    assert not result.isError
                    assert result.structuredContent == dispatcher.call(name, arguments)
                    assert json.loads(result.content[0].text) == result.structuredContent
                for name in ('query_records', 'ripl_query_records'):
                    page = await client.call_tool(name, args)
                    assert not page.isError and page.structuredContent == {'result': expected}
                    missing = await client.call_tool(name, {**args, 'A': 28})
                    assert missing.isError
                    assert missing.structuredContent == dispatcher.call(name, {**args, 'A': 28})
                    assert missing.structuredContent['error']['code'] == 'record_not_found'

                # A long-running server must notice a new checksum even for a cached table.
                (old.path / 'resonances/resonances0.dat.sha256').write_text('0' * 64 + '  resonances0.dat\n')
                replay = await client.call_tool(prefix + 'replay', {'manifest': expected['manifest']})
                page = replay.structuredContent['result']
                assert 'resonances0.dat.sha256' in page['warnings'][0]
                assert page['manifest']['warnings'] == page['warnings']

    asyncio.run(asyncio.wait_for(request(), timeout=15))


def test_chain_tool_matches_python_analysis(mass_libraries):
    from riplpy.analysis import compare_chain

    legacy, modern = mass_libraries
    tools = RiplTools(modern, additional_libraries={'legacy': legacy})
    result = tools.call('ripl_compare_chain', {
        'left_dataset': 'masses.frdm2012', 'right_dataset': 'masses.frdm1995',
        'element': 'Al', 'other_library': 'legacy', 'reference_dataset': 'masses.ame20',
    })
    expected = compare_chain(modern, 'masses.frdm2012', 'masses.frdm1995', element='Al',
                             other_library=legacy, reference_dataset='masses.ame20')
    assert result == {'result': expected.as_dict()}
    assert result['result']['rows'][0]['left_minus_right'] == -0.5
    assert result['result']['rows'][0]['reference_status'] == 'measured'
    assert result['result']['rows'][0]['reference_uncertainty'] == 0.01


def test_tools_accept_elements_beyond_oganesson(mass_libraries):
    from riplpy import Nuclide
    from riplpy.masses import frdm12

    _, modern = mass_libraries
    nucleus = Nuclide(Z=119, A=300)
    frdm12.write_ascii_file(modern.path / 'masses' / 'mass-frdm12.dat',
                            {nucleus: frdm12.Entry(n=nucleus, flag=0, Mth=210.0)})
    tools = RiplTools(modern)
    for selector in ({'Z': 119, 'A': 300}, {'nuclide': 'Uue-300'}):
        page = tools.call('ripl_query_records', {'dataset': 'masses.frdm2012', **selector})
        assert page['result']['records'][0]['Mth'] == 210.0
    chain = tools.call('ripl_compare_chain', {
        'left_dataset': 'masses.frdm2012', 'right_dataset': 'masses.frdm2012', 'element': 119})
    assert chain['result']['recipe']['element'] == 'Uue'
    # Clients check arguments against the published schemas before sending them.
    schemas = json.dumps(RiplTools.definitions())
    assert f'"maximum": {MAX_Z}}}' in schemas and '"maximum": 118}' not in schemas


def test_named_libraries_and_catalog_details(libraries):
    old, modern = libraries
    tools = RiplTools(modern, additional_libraries={'legacy': old})
    dataset = 'resonances.swave'
    arguments = {'library': 'legacy', 'dataset': dataset, 'nuclide': 'Al-27'}
    expected = old.query(dataset, nuclide='Al-27')
    assert tools.call('list_libraries', {}) == {'result': {'libraries': {
        'default': 'ripl4', 'legacy': 'ripl3',
    }}}
    summary = tools.call('ripl_list_datasets', {'library': 'legacy', 'section': 'resonances'})['result']
    full = tools.call('ripl_list_datasets', {'library': 'legacy', 'detail': 'full',
                                            'section': 'resonances'})['result']
    assert full == old.list_datasets('resonances')
    assert [row['dataset'] for row in summary] == [row['dataset'] for row in full]
    assert all('fields' not in row and row['release'] == 'ripl3' for row in summary)
    assert tools.call('ripl_describe_dataset', {'library': 'legacy', 'dataset': dataset}) == {
        'result': old.describe_dataset(dataset),
    }
    assert tools.call('ripl_query_records', arguments) == {'result': expected}
    assert tools.call('ripl_compare_records', {**arguments, 'other_dataset': dataset}) == {
        'result': {'left': expected, 'right': expected},
    }
    assert tools.call('replay', {'library': 'legacy', 'manifest': expected['manifest']}) == {
        'result': {**expected, 'verification': {'source': 'verified', 'result': 'verified'}},
    }
    denied = tools.call('ripl_replay', {'library': str(old.path), 'manifest': expected['manifest']})
    assert denied['error']['code'] == 'unknown_library'


def test_tool_schema_handles_null_and_conflicting_selectors(libraries):
    jsonschema = pytest.importorskip('jsonschema')
    old, _ = libraries
    tools = RiplTools(old)
    dataset = 'resonances.swave'
    schemas = {tool['name']: jsonschema.Draft202012Validator(tool['input_schema'])
               for tool in tools.contract()['tools']}

    query = 'ripl_query_records'
    assert schemas[query].is_valid({'dataset': dataset, 'nuclide': ['Al', 27], 'Z': None})
    assert 'result' in tools.call(query, {'dataset': dataset, 'nuclide': ['Al', 27], 'Z': None})
    for args in ({'nuclide': ['Al', '27']}, {'A': 27}, {'nuclide': 'Al-27', 'identifier': 1}):
        args = {'dataset': dataset, **args}
        assert not schemas[query].is_valid(args)
        assert tools.call(query, args)['error']['code'] == 'invalid_query'

    compare = 'ripl_compare_records'
    pair = {'dataset': dataset, 'other_dataset': dataset, 'Z': 13, 'A': 27, 'nuclide': None}
    assert schemas[compare].is_valid(pair)
    assert 'result' in tools.call(compare, pair)
    conflict = {**pair, 'nuclide': 'Al-27'}
    assert not schemas[compare].is_valid(conflict)
    assert tools.call(compare, conflict)['error']['code'] == 'invalid_query'


def test_batch_tool_slices_and_preserves_other_results(libraries):
    old, _ = libraries
    folder = old.path / 'densities/level-densities-hfb'
    folder.mkdir(parents=True)
    (folder / 'z008.tab').write_text(
        '*  Z=  8 A= 16: Positive-Parity Spin-dependent Level Density *\n'
        ' U[MeV] T[MeV] NCUMUL RHOOBS RHOTOT J=0\n'
        ' 0.25 0.112 6.0 49.3 669.0 2.5\n'
    )
    tools = RiplTools(old)
    response = tools.call('ripl_get_records', {
        'dataset': 'densities.hfb', 'nuclides': ['16O', 'invalid', 'O-18'],
        'parity': 'positive', 'spin': '0', 'energy': [0.2, 0.3],
    })['result']
    assert response[0]['result']['records'][0]['positive_parity']['U'] == [0.25]
    assert response[0]['result']['records'][0]['positive_parity']['spin_labels'] == ['0']
    assert response[1]['selector'] == 'invalid'
    assert response[1]['error']['code'] == 'invalid_query'
    assert response[2]['error']['code'] == 'record_not_found'


def test_oversized_query_retries_with_a_pinned_smaller_page(libraries, monkeypatch):
    from riplpy import agent_tools

    old, _ = libraries
    source = old.path / 'resonances/resonances0.dat'
    with source.open('a') as stream:
        stream.write(
            ' 15 P   31  0.5   7.937  5.00E+01  1.20E+01   0.42  0.20  2000  400  08M\n'
        )
    dataset = 'resonances.swave'
    tools = RiplTools(old)
    first = old.query(dataset, limit=1)
    limit = len(agent_tools._tool_json({'result': first}).encode('utf-8'))
    monkeypatch.setattr(agent_tools, '_MAX_RESULT_BYTES', limit)
    result = tools.call('ripl_query_records', {'dataset': dataset, 'limit': 2})
    assert result == {'result': first}
    assert result['result']['next_offset'] == 1

    monkeypatch.setattr(agent_tools, '_MAX_RESULT_BYTES', 10)
    error = tools.call('ripl_query_records', {'dataset': dataset, 'limit': 1})['error']
    assert error['code'] == 'result_too_large'
    assert error['details']['max_bytes'] == 10
    assert error['details']['encoded_bytes'] == limit
    assert 'fields' in error['details']['narrow_by']
    catalog_error = tools.call('list_datasets', {'section': 'resonances', 'detail': 'full'})['error']
    assert catalog_error['details']['retry'] == {
        'tool': 'ripl_list_datasets', 'arguments': {'section': 'resonances', 'detail': 'summary'},
    }


def test_cli_jsonl_streams_records_and_provenance(libraries, capsys):
    old, _ = libraries
    file = old.path / 'resonances/resonances0.dat'
    with file.open('a') as source:
        source.write(
            ' 15 P   31  0.5   7.937  5.00E+01  1.20E+01   0.42  0.20  2000  400  08M\n'
        )
    assert main(['--path', str(old.path), 'query', 'resonances.swave',
                 '--jsonl', '--limit', '1']) == 0
    lines = [json.loads(line) for line in capsys.readouterr().out.splitlines()]
    assert [line['record']['n']['A'] for line in lines] == [27, 31]
    assert lines[0]['source'] == lines[1]['source']
    page = old.query('resonances.swave')
    locator = page['citation']['locator']
    for index, line in enumerate(lines):
        assert line['citation'] == {
            **page['citation'], 'locator': {**locator, 'records': [locator['records'][index]]},
        }


def test_python_function_tool_and_cli_compare_same_sources(libraries, capsys, tmp_path):
    old, modern = libraries
    from riplpy.resonances import pwave, swave

    db = swave.load(file_path=str(old.path / 'resonances/resonances0.dat'))
    pwave.write_ascii_file(str(modern.path / 'resonances/resonances_L0.dat'), db.data)
    name = 'resonances.swave'
    expected = old.compare_records(name, name, Z=13, A=27, other=modern)
    result = RiplTools(old, additional_libraries={'modern': modern}).call('compare_records', {
        'dataset': name, 'other_dataset': name, 'Z': 13, 'A': 27, 'other_library': 'modern',
    })
    assert result == {'result': expected}
    assert [expected[side]['source']['release'] for side in ('left', 'right')] == ['ripl3', 'ripl4']
    assert main(['--path', str(old.path), 'compare', name, name,
                 '--other-path', str(modern.path), '--z', '13', '--a', '27']) == 0
    assert json.loads(capsys.readouterr().out) == expected
    manifest_path = tmp_path / 'manifest.json'
    manifest_path.write_text(json.dumps(expected['right']['manifest']))
    assert main(['--path', str(modern.path), 'replay', str(manifest_path)]) == 0
    assert json.loads(capsys.readouterr().out) == {
        **expected['right'], 'verification': {'source': 'verified', 'result': 'verified'}}


@pytest.mark.parametrize('arguments,options', [
    ({}, []),
    ({'Z': 13}, ['--z', '13']),
    ({'nuclide': 'Al-27', 'Z': 13}, ['--nuclide', 'Al-27', '--z', '13']),
    ({'nuclide': 'Al-27', 'Z': 13, 'A': 27}, ['--nuclide', 'Al-27', '--z', '13', '--a', '27']),
])
def test_compare_rejects_missing_or_conflicting_selectors(libraries, capsys, arguments, options):
    old, _ = libraries
    dataset = 'resonances.swave'
    tool = RiplTools(old).call('ripl_compare_records', {
        'dataset': dataset, 'other_dataset': dataset, **arguments,
    })
    assert tool['error']['code'] == 'invalid_query'
    assert main(['--path', str(old.path), 'compare', dataset, dataset, *options]) == 1
    assert json.loads(capsys.readouterr().err) == tool


def test_offline_catalog_and_skill_need_no_installation(capsys):
    assert main(['schema']) == 0
    catalog = json.loads(capsys.readouterr().out)
    assert catalog['schema_version'] == '1.0'
    assert 'status' not in catalog['datasets'][0]
    assert main(['skill']) == 0
    assert 'name: ripl-research' in capsys.readouterr().out


def test_mcp_stdio_supports_independent_json_rpc_client(libraries):
    import asyncio
    import os
    import sys

    pytest.importorskip('mcp')
    old, _ = libraries

    async def check():
        proc = await asyncio.create_subprocess_exec(
            sys.executable, '-m', 'riplpy.mcp_server', '--path', str(old.path),
            env={**os.environ, 'RIPL_LOCATION': str(old.path)},
            stdin=asyncio.subprocess.PIPE, stdout=asyncio.subprocess.PIPE,
        )

        async def send(message):
            proc.stdin.write(json.dumps({'jsonrpc': '2.0', **message}).encode() + b'\n')
            await proc.stdin.drain()

        async def request(id_, method, params):
            await send({'id': id_, 'method': method, 'params': params})
            response = json.loads(await proc.stdout.readline())
            assert response['id'] == id_ and 'error' not in response
            return response['result']

        try:
            await request(1, 'initialize', {'protocolVersion': '2025-11-25',
                                           'capabilities': {},
                                           'clientInfo': {'name': 'raw-client', 'version': '1'}})
            await send({'method': 'notifications/initialized'})
            result = await request(2, 'tools/call', {
                'name': 'ripl_query_records',
                'arguments': {'dataset': 'resonances.swave', 'Z': 13, 'A': 27},
            })
            assert result['structuredContent']['result'] == old.query('resonances.swave', Z=13, A=27)
            invalid = await request(3, 'tools/call', {
                'name': 'query_records', 'arguments': {'dataset': 'resonances.swave', 'path': '/'},
            })
            assert invalid['isError']
            assert invalid['structuredContent']['error']['code'] == 'invalid_arguments'
        finally:
            proc.stdin.close()
            await proc.wait()

    asyncio.run(asyncio.wait_for(check(), timeout=15))


def test_error_answers_match_the_advertised_output_schema(libraries):
    """An MCP client may check every answer, errors included, against outputSchema."""
    jsonschema = pytest.importorskip('jsonschema')
    old, _ = libraries
    tools = RiplTools(old)
    schemas = {tool['name']: tool['outputSchema'] for tool in tools.definitions('mcp')}
    answers = [(name, tools.call(name, arguments)) for name, arguments in (
        ('ripl_query_records', {'dataset': 'resonances.swave', 'Z': 13, 'A': 27}),
        ('ripl_query_records', {'dataset': 'resonances.swave', 'Z': 13, 'A': 28}),
        ('ripl_query_records', {'dataset': 'resonances.swave', 'path': '/'}),
        ('ripl_describe_dataset', {'dataset': 'resonances.swave'}),
        ('ripl_describe_dataset', {'dataset': 'nope'}),
        ('ripl_list_datasets', {'section': 'nowhere'}),
        ('ripl_get_records', {'dataset': 'resonances.swave', 'nuclides': []}),
        ('ripl_compare_records', {'dataset': 'resonances.swave', 'other_dataset': 'resonances.swave'}),
        ('ripl_replay', {'manifest': {}}),
        ('ripl_compare_chain', {'left_dataset': 'nope', 'right_dataset': 'nope', 'element': 'Al'}),
        ('ripl_list_libraries', {'unexpected': 1}),
    )]
    assert [next(iter(answer)) for _, answer in answers].count('error') == 9
    for name, answer in answers:
        jsonschema.Draft202012Validator(schemas[name]).validate(answer)
    schema = jsonschema.Draft202012Validator(schemas['ripl_list_libraries'])
    result, error = {'result': {'libraries': {}}}, {'error': {'code': 'unknown_library', 'message': ''}}
    assert schema.is_valid(result) and schema.is_valid(error)
    assert not schema.is_valid({}) and not schema.is_valid({**result, **error})
    assert not schema.is_valid({**result, 'other': 1})


def test_provider_tool_schemas_share_the_same_inputs():
    portable = RiplTools.definitions()
    responses = RiplTools.definitions('openai-responses')
    chat = RiplTools.definitions('openai-chat-completions')
    anthropic = RiplTools.definitions('anthropic')
    mcp = RiplTools.definitions('mcp')
    contract = RiplTools.contract()
    assert responses == RiplTools.definitions('openai')
    assert contract['schema_version'] == TOOL_CONTRACT_VERSION == '1.0'
    for base, res, completion, claude, tool, spec in zip(
            portable, responses, chat, anthropic, mcp, contract['tools'], strict=True):
        assert res == {'type': 'function', **base, 'strict': False}
        assert completion == {'type': 'function', 'function': {**base, 'strict': False}}
        assert claude == {
            'name': base['name'], 'description': base['description'],
            'input_schema': base['parameters'],
        }
        assert base['name'] == tool['name'] == spec['name']
        assert base['parameters'] == tool['inputSchema'] == spec['input_schema']
        assert tool['outputSchema'] == spec['output_schema']
        assert spec['aliases'] == [spec['name'].removeprefix('ripl_')]
    catalog_index = next(i for i, spec in enumerate(portable) if spec['name'] == 'ripl_list_datasets')
    expected = dict(portable[catalog_index]['parameters']['properties'])
    portable[catalog_index]['parameters']['properties'].clear()
    contract['tools'][catalog_index]['input_schema']['properties'].clear()
    assert RiplTools.definitions()[catalog_index]['parameters']['properties'] == expected


def test_cli_exposes_contract_and_legacy_tool_names(capsys):
    assert main(['tool-schemas', '--format', 'contract']) == 0
    assert json.loads(capsys.readouterr().out) == RiplTools.contract()
    assert main(['tool-schemas', '--format', 'openai-chat-completions', '--legacy-tool-names']) == 0
    definitions = json.loads(capsys.readouterr().out)
    assert definitions == RiplTools.definitions('openai-chat-completions', legacy_names=True)
    assert [tool['function']['name'] for tool in definitions] == [
        spec['aliases'][0] for spec in RiplTools.contract()['tools']
    ]
