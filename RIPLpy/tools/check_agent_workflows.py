"""Run the published agent workflows against two local RIPL installations."""

import argparse
import asyncio
import json
import os
from pathlib import Path
import subprocess
import sys

from riplpy import RiplLibrary
from riplpy.agent_tools import RiplTools
from riplpy.analysis import compare_chain


def python_cli(root, command):
    return json.loads(subprocess.check_output(
        [sys.executable, '-m', 'riplpy.cli', '--path', str(root), *command],
        env={**os.environ, 'RIPL_LOCATION': str(root)}, text=True,
    ))


def verified(page):
    """Return what a replay of ``page`` should give."""
    return {**page, 'verification': {'source': 'verified', 'result': 'verified'}}


async def check(args):
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    old = RiplLibrary.open(args.ripl3, 'ripl3')
    new = RiplLibrary.open(args.ripl4, 'ripl4')
    tools = RiplTools(new, additional_libraries={'legacy': old})
    cases = (
        (
            'ripl_compare_records',
            {'dataset': 'masses.frdm2012', 'other_dataset': 'masses.frdm1995',
             'other_library': 'legacy', 'Z': 82, 'A': 208,
             'fields': ['Mth'], 'other_fields': ['Mth']},
            ['compare', 'masses.frdm2012', 'masses.frdm1995', '--z', '82', '--a', '208',
             '--other-path', str(old.path), '--field', 'Mth', '--other-field', 'Mth'],
            new.compare_records('masses.frdm2012', 'masses.frdm1995', Z=82, A=208,
                                other=old, fields=['Mth'], other_fields=['Mth']),
        ),
        (
            'ripl_query_records',
            {'dataset': 'gamma.experiment_slo_errors', 'Z': 82, 'A': 208},
            ['query', 'gamma.experiment_slo_errors', '--z', '82', '--a', '208'],
            new.query('gamma.experiment_slo_errors', Z=82, A=208),
        ),
        (
            'ripl_query_records',
            {'dataset': 'densities.bsk14_comb', 'Z': 26, 'A': 57, 'parity': 'positive',
             'spin': '3/2', 'energy': [0.0, 2.0]},
            ['query', 'densities.bsk14_comb', '--z', '26', '--a', '57',
             '--parity', 'positive', '--spin', '3/2', '--energy', '0', '2'],
            new.query('densities.bsk14_comb', Z=26, A=57, parity='positive',
                      spin='3/2', energy=(0.0, 2.0)),
        ),
    )

    server = StdioServerParameters(
        command=sys.executable,
        args=['-m', 'riplpy.mcp_server', '--path', str(new.path),
              '--library', f'legacy={old.path}'],
        env={**os.environ, 'RIPL_LOCATION': str(new.path)},
    )
    async with stdio_client(server) as (reader, writer):
        async with ClientSession(reader, writer) as client:
            await client.initialize()
            discovered = {tool.name for tool in (await client.list_tools()).tools}
            assert discovered == {tool['name'] for tool in tools.definitions()}
            for name, arguments, command, expected in cases:
                assert python_cli(new.path, command) == expected
                assert tools.call(name, arguments) == {'result': expected}
                assert tools.call(name.removeprefix('ripl_'), arguments) == {'result': expected}
                reply = await client.call_tool(name, arguments)
                assert not reply.isError and reply.structuredContent == {'result': expected}
                if name == 'ripl_compare_records':
                    assert new.replay(expected['left']['manifest']) == verified(expected['left'])
                    assert old.replay(expected['right']['manifest']) == verified(expected['right'])
                    pages = [expected['left'], expected['right']]
                else:
                    assert new.replay(expected['manifest']) == verified(expected)
                    pages = [expected]
                for page in pages:
                    citation = page['citation']
                    assert citation == page['manifest']['citation']
                    assert citation['source']['dataset'] == page['source']['dataset']
                    assert citation['checksum']['digest'] == page['source']['sha256']
                    assert len(citation['locator']['records']) == len(page['records'])
                print(f"{name} {arguments['dataset']}: Python, CLI, function tools, MCP and replay agree")

            query = await client.call_tool('ripl_query_records', {
                'library': 'legacy', 'dataset': 'masses.frdm1995', 'nuclide': '68Ge', 'fields': ['Mth'],
            })
            assert not query.isError
            result = query.structuredContent['result']
            replay = await client.call_tool('ripl_replay', {'library': 'legacy', 'manifest': result['manifest']})
            assert not replay.isError and replay.structuredContent['result'] == verified(result)
            print('Named RIPL-3 query and replay agree over MCP')

            chain_args = {
                'left_dataset': 'masses.frdm2012', 'right_dataset': 'masses.frdm1995',
                'element': 'Ge', 'other_library': 'legacy', 'reference_dataset': 'masses.ame20',
            }
            chain = compare_chain(new, 'masses.frdm2012', 'masses.frdm1995', element='Ge',
                                  other_library=old, reference_dataset='masses.ame20').as_dict()
            assert chain['summary']['paired_models_or_tables'] > 0
            assert chain['summary']['measured_reference'] > 0
            assert python_cli(new.path, ['compare-chain', 'masses.frdm2012', 'masses.frdm1995',
                                         '--other-path', str(old.path), '--element', 'Ge',
                                         '--reference', 'masses.ame20']) == chain
            assert tools.call('ripl_compare_chain', chain_args) == {'result': chain}
            chain_reply = await client.call_tool('ripl_compare_chain', chain_args)
            assert not chain_reply.isError and chain_reply.structuredContent == {'result': chain}
            print(f"Germanium chain: {chain['summary']['rows']} rows agree across Python, CLI, direct tools, and MCP")

    comparison, fits, density = [case[3] for case in cases]
    assert comparison['left']['source']['release'] == 'ripl4'
    assert comparison['right']['source']['release'] == 'ripl3'
    assert all(comparison[side]['units']['Mth'] == 'MeV' for side in ('left', 'right'))
    assert len(fits['records']) > 1
    assert all(record['reference'] and record['dEr1'] is not None for record in fits['records'])
    block = density['records'][0]['positive_parity']
    assert block['spin_labels'] == ['03/2'] and block['U']
    assert all(0.0 <= energy <= 2.0 for energy in block['U'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ripl3', type=Path)
    parser.add_argument('ripl4', type=Path)
    asyncio.run(asyncio.wait_for(check(parser.parse_args()), timeout=60))
