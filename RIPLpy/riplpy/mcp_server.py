"""Local stdio MCP adapter for the shared RIPLpy agent tools."""

import argparse
import asyncio
from importlib.resources import files

from . import __version__
from .agent_tools import RiplTools, _tool_json
from .library import QueryError, RiplLibrary, dataset_catalog


def create_server(library: RiplLibrary, *, additional_libraries=None, legacy_names=False):
    """Create a read-only server for one explicitly configured library."""
    from mcp.server import Server
    from mcp.server.lowlevel.helper_types import ReadResourceContents
    from mcp.types import CallToolResult, Resource, TextContent, Tool

    tools = RiplTools(library, additional_libraries=additional_libraries)
    server = Server('riplpy', version=__version__)

    resources = {
        'riplpy://catalog/schema': ('Dataset schemas and release coverage', dataset_catalog),
        'riplpy://tools/contract': ('Versioned RIPLpy tool contract', tools.contract),
        'riplpy://catalog/installation': ('Dataset availability in the default installation',
                                         lambda: {'release': library.release,
                                                  'datasets': tools.list_datasets(detail='full')}),
        'riplpy://catalog/libraries': ('Names and releases of configured libraries', tools.list_libraries),
    }
    skill_uri = 'riplpy://skills/ripl-research'
    skill = files('riplpy').joinpath('skills/ripl-research/SKILL.md')

    @server.list_resources()
    async def list_resources():
        return [Resource(uri=uri, name=name, mimeType='application/json')
                for uri, (name, _) in resources.items()] + [
                    Resource(uri=skill_uri, name='RIPL research skill', mimeType='text/markdown'),
                ]

    @server.read_resource()
    async def read_resource(uri):
        uri = str(uri)
        if uri == skill_uri:
            content = await asyncio.to_thread(skill.read_text, encoding='utf-8')
            return [ReadResourceContents(content=content, mime_type='text/markdown')]
        try:
            _, get = resources[uri]
        except KeyError:
            raise ValueError('Unknown RIPLpy resource.') from None
        content = _tool_json(await asyncio.to_thread(get))
        return [ReadResourceContents(content=content, mime_type='application/json')]

    @server.list_tools()
    async def list_tools():
        return [Tool(**tool) for tool in tools.definitions('mcp', legacy_names=legacy_names)]

    @server.call_tool(validate_input=False)
    async def call_tool(name, arguments):
        result = await asyncio.to_thread(tools.call, name, arguments)
        return CallToolResult(
            content=[TextContent(type='text', text=_tool_json(result))],
            structuredContent=result,
            isError='error' in result,
        )

    return server


async def _serve(library, additional_libraries, *, legacy_names=False):
    from mcp.server.stdio import stdio_server

    server = create_server(library, additional_libraries=additional_libraries, legacy_names=legacy_names)
    async with stdio_server() as (reader, writer):
        await server.run(reader, writer, server.create_initialization_options())


def main(argv=None):
    parser = argparse.ArgumentParser(prog='riplpy-mcp')
    parser.add_argument('--path', help='RIPL installation directory')
    parser.add_argument('--release', choices=('auto', 'ripl3', 'ripl4'), default='auto')
    parser.add_argument('--library', action='append', default=[], metavar='NAME=PATH',
                        help='Configure a named installation for discovery, queries and replay')
    parser.add_argument('--legacy-tool-names', action='store_true',
                        help='Advertise the original names instead of the qualified ripl_ names')
    args = parser.parse_args(argv)
    try:
        import mcp  # noqa: F401
    except ImportError:
        parser.error('Install riplpy[mcp] to use the MCP server.')
    try:
        library = RiplLibrary.open(args.path, version=args.release)
        additional = {}
        for item in args.library:
            name, separator, directory = item.partition('=')
            if not separator or not name.strip() or not directory or name == 'default' or name in additional:
                parser.error('Use unique --library NAME=PATH entries. The default name is reserved.')
            additional[name] = RiplLibrary.open(directory)
    except QueryError as exc:
        parser.error(str(exc))
    asyncio.run(_serve(library, additional, legacy_names=args.legacy_tool_names))


if __name__ == '__main__':
    main()
