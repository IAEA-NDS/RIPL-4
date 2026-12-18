"""Provider-neutral tool definitions for the RIPLpy query API."""

from copy import deepcopy
from dataclasses import dataclass
from inspect import signature
import json

from .elements import MAX_Z
from .library import QueryError, RiplLibrary


TOOL_CONTRACT_VERSION = '1.0'
TOOL_SCHEMA_FORMATS = (
    'portable', 'mcp', 'openai-responses', 'openai-chat-completions', 'anthropic', 'openai',
)
_MAX_RESULT_BYTES = 262144

_DATASET = {'type': 'string', 'description': 'Canonical dataset ID from the dataset listing.'}
_LIBRARY = {'type': 'string', 'description': 'Name from the configured library listing.'}
_Z = {'type': 'integer', 'minimum': 0, 'maximum': MAX_Z}
_A = {'type': 'integer', 'minimum': 0, 'description': 'Mass number. Use 0 for natural composition.'}
_N = {'type': 'integer', 'minimum': 0, 'description': 'Neutron number.'}
_NUCLIDE = {
    'description': ('Isotope name such as Ge-68, numeric ZA, [Z or symbol, A], '
                    'or an object specifying Z or sym and A or N.'),
    'anyOf': [
        {'type': 'string'},
        {'type': 'integer', 'minimum': 0},
        {'type': 'array', 'minItems': 2, 'maxItems': 2,
         'prefixItems': [{'anyOf': [_Z, {'type': 'string'}]}, _A], 'items': False},
        *[
            {'type': 'object', 'properties': {element: element_schema, count: count_schema},
             'required': [element, count], 'additionalProperties': False}
            for element, element_schema in (('Z', _Z), ('sym', {'type': 'string'}))
            for count, count_schema in (('A', _A), ('N', _N))
        ],
    ],
}
_FIELDS = {'type': 'array', 'items': {'type': 'string'}}
_LIMIT = {'type': 'integer', 'minimum': 1, 'maximum': 500}
_SLICE = {
    'energy': {'type': 'array', 'items': {'type': 'number'}, 'minItems': 2, 'maxItems': 2,
               'description': 'Inclusive energy bounds in MeV on the dataset’s declared axis.'},
    'parity': {'type': 'string', 'enum': ['positive', 'negative']},
    'spin': {'type': 'string', 'pattern': r'^\d+(?:/2)?$',
             'description': 'A tabulated spin, e.g. 2 or 3/2.'},
}


def _nullable(schema):
    return {'anyOf': [schema, {'type': 'null'}]}


def _selected(name):
    return {'required': [name], 'properties': {name: {'not': {'type': 'null'}}}}


_SELECTORS = {name: _nullable(schema) for name, schema in {
    'Z': _Z, 'A': _A, 'nuclide': _NUCLIDE,
}.items()}
_QUERY = {
    **_SELECTORS, 'identifier': _nullable({'type': 'integer'}),
    'fields': _nullable(_FIELDS), 'limit': _LIMIT, 'offset': {'type': 'integer', 'minimum': 0},
    'all_fits': {'type': 'boolean'},
    **{name: _nullable(schema) for name, schema in _SLICE.items()},
    'expected_sha256': _nullable({'type': 'string', 'pattern': '^[0-9a-f]{64}$',
                                   'description': 'Require the source checksum from an earlier result.'}),
}


def _object_schema(properties, required):
    return {
        'type': 'object', 'properties': properties, 'required': required,
        'additionalProperties': False,
    }


_ERROR = _object_schema({
    'code': {'type': 'string'}, 'message': {'type': 'string'},
    'details': {'type': 'object'},
}, ['code', 'message'])
_PAGE_PROPERTIES = {
    'schema_version': {'type': 'string'},
    'records': {'type': 'array', 'items': {'type': 'object'}},
    'next_offset': {'type': ['integer', 'null'], 'minimum': 0},
    'units': {'type': 'object', 'additionalProperties': {'type': 'string'}},
    'source': {'type': 'object'},
    'citation': {'type': 'object'},
    'manifest': {'type': 'object'},
}
_PAGE = {'type': 'object', 'properties': {
    **_PAGE_PROPERTIES, 'warnings': {'type': 'array', 'items': {'type': 'string'}}}, 'required': list(_PAGE_PROPERTIES)}
_DATASET_DESCRIPTION = {
    'type': 'object', 'required': ['dataset', 'release', 'status'],
    'properties': {
        'dataset': {'type': 'string'}, 'release': {'type': 'string'}, 'status': {'type': 'string'},
    },
}


def _tool_json(payload):
    return json.dumps(payload, allow_nan=False, ensure_ascii=False, separators=(',', ':'))


def _sized_result(handler, arguments):
    result = {'result': handler(**arguments)}
    try:
        size = len(_tool_json(result).encode('utf-8'))
    except (TypeError, ValueError) as exc:
        raise QueryError('invalid_source_value',
                         'Source contains a value that cannot be represented in JSON.') from exc
    return result, size


@dataclass(frozen=True)
class _Tool:
    alias: str
    description: str
    input_schema: dict
    result_schema: dict

    @property
    def name(self):
        return f'ripl_{self.alias}'

    def output_schema(self):
        """Describe every answer of a call: a result, or an error object.

        Some MCP clients compare each answer with this schema, a failed call
        included, and give the user a schema violation in place of the answer.
        """
        return {
            'type': 'object',
            'properties': {'result': self.result_schema, 'error': _ERROR},
            'oneOf': [{'required': ['result']}, {'required': ['error']}],
            'additionalProperties': False,
        }


_TOOLS = (
    _Tool('list_libraries', 'Discover configured library names and releases.',
          _object_schema({}, []),
          {'type': 'object', 'properties': {
              'libraries': {'type': 'object', 'additionalProperties': {'type': 'string'}},
          }, 'required': ['libraries']}),
    _Tool('list_datasets',
          'Discover datasets and their availability. Use describe_dataset for field details.',
          _object_schema({'section': _nullable({'type': 'string'}), 'library': _LIBRARY,
                          'detail': {'type': 'string', 'enum': ['summary', 'full'],
                                     'default': 'summary'}}, []),
          {'type': 'array', 'items': _DATASET_DESCRIPTION}),
    _Tool('describe_dataset',
          'Inspect a dataset schema, units and source availability.',
          _object_schema({'dataset': _DATASET, 'library': _LIBRARY}, ['dataset']),
          _DATASET_DESCRIPTION),
    _Tool('get_records',
          'Look up a batch of nuclides and report failures per nuclide.',
          _object_schema({
              'dataset': _DATASET, 'library': _LIBRARY, 'fields': _nullable(_FIELDS), 'limit': _LIMIT,
              'all_fits': {'type': 'boolean'},
              **{name: _nullable(schema) for name, schema in _SLICE.items()},
              'nuclides': {'type': 'array', 'minItems': 1, 'maxItems': 50, 'items': _NUCLIDE},
          }, ['dataset', 'nuclides']),
          {'type': 'array', 'items': {
              'type': 'object',
              'properties': {'nuclide': {'type': ['object', 'null']}, 'selector': {},
                             'result': _PAGE, 'error': _ERROR},
              'required': ['nuclide'],
              'oneOf': [{'required': ['result']}, {'required': ['error']}],
          }}),
    _Tool('query_records',
          'Query a page of RIPL records with provenance. Continue with next_offset and the source checksum.',
          {
              **_object_schema({'dataset': _DATASET, 'library': _LIBRARY, **_QUERY}, ['dataset']),
              'allOf': [
                  {'if': _selected('nuclide'), 'then': {'not': {'anyOf': [
                      _selected(name) for name in ('Z', 'A', 'identifier')
                  ]}}},
                  {'if': _selected('A'), 'then': _selected('Z')},
                  {'if': _selected('identifier'), 'then': {'not': _selected('Z')}},
              ],
          },
          _PAGE),
    _Tool('compare_records',
          'Retrieve independently cited records using nuclide or Z and A.',
          {
              **_object_schema({
                  'dataset': _DATASET, 'other_dataset': _DATASET, **_SELECTORS,
                  'fields': _nullable(_FIELDS), 'other_fields': _nullable(_FIELDS), 'limit': _LIMIT,
                  'library': _LIBRARY, 'other_library': _nullable(_LIBRARY),
              }, ['dataset', 'other_dataset']),
              'oneOf': [
                  {'allOf': [_selected('nuclide'),
                             {'not': {'anyOf': [_selected('Z'), _selected('A')]}}]},
                  {'allOf': [_selected('Z'), _selected('A'), {'not': _selected('nuclide')}]},
              ],
          },
          {'type': 'object', 'required': ['left', 'right'], 'properties': {
              'left': _PAGE, 'right': _PAGE,
          }}),
    _Tool('replay', 'Verify and replay a saved query manifest using a configured library.',
          _object_schema({'manifest': {'type': 'object'}, 'library': _LIBRARY}, ['manifest']),
          _PAGE),
    _Tool('compare_chain', 'Compare one isotope chain across compatible atomic mass-excess tables.',
          {
              **_object_schema({
                  'left_dataset': _DATASET, 'right_dataset': _DATASET,
                  'element': {'oneOf': [{'type': 'string'},
                                        {'type': 'integer', 'minimum': 1, 'maximum': MAX_Z}]},
                  'library': _LIBRARY, 'other_library': _nullable(_LIBRARY),
                  'left_field': {'type': 'string'}, 'right_field': {'type': 'string'},
                  'reference_dataset': _nullable(_DATASET), 'reference_library': _nullable(_LIBRARY),
                  'reference_field': {'type': 'string'},
              }, ['left_dataset', 'right_dataset', 'element']),
              'if': _selected('reference_library'), 'then': _selected('reference_dataset'),
          },
          {'type': 'object', 'required': ['recipe', 'inputs', 'rows', 'units', 'summary'],
           'properties': {
               'recipe': {'type': 'object'}, 'inputs': {'type': 'object'},
               'rows': {'type': 'array', 'items': {'type': 'object'}},
               'units': {'type': 'object', 'additionalProperties': {'type': 'string'}},
               'summary': {'type': 'object'},
           }}),
)


class RiplTools:
    """Read-only agent tools bound to a library selected by the application."""

    def __init__(self, library: RiplLibrary, *, additional_libraries=None):
        self.library = library
        self._libraries = {'default': library, **(additional_libraries or {})}
        if self._libraries['default'] is not library or not all(
            isinstance(name, str) and name and isinstance(value, RiplLibrary)
            for name, value in self._libraries.items()
        ):
            raise ValueError('Use named RiplLibrary instances. The default name is reserved.')
        self._tools = {name: tool for tool in _TOOLS for name in (tool.name, tool.alias)}

    def _resolve_library(self, name):
        library = self._libraries.get(name) if isinstance(name, str) else None
        if library is None:
            raise QueryError('unknown_library', f'Unknown configured library: {name}')
        return library

    def list_libraries(self):
        """Return configured library names and releases without local paths."""
        return {'libraries': {name: library.release for name, library in self._libraries.items()}}

    def list_datasets(self, section=None, *, library='default', detail='summary'):
        """List datasets for a library, with full field schemas on request."""
        if detail not in ('summary', 'full'):
            raise QueryError('invalid_query', 'Use summary or full dataset detail.')
        selected = self._resolve_library(library)
        if detail == 'full':
            return selected.list_datasets(section)
        keys = ('dataset', 'release', 'status', 'key', 'partitioned_by', 'aliases',
                'required_selectors', 'supports_nuclide_selector', 'supports_energy_slice',
                'supports_spin_slice')
        return [{key: row[key] for key in keys if key in row}
                for row in selected.list_datasets(section)]

    def describe_dataset(self, dataset, *, library='default'):
        return self._resolve_library(library).describe_dataset(dataset)

    def get_records(self, dataset, nuclides, *, library='default', **query):
        return self._resolve_library(library).get_records(dataset, nuclides, **query)

    def query_records(self, dataset, *, library='default', **query):
        return self._resolve_library(library).query(dataset, **query)

    def replay(self, manifest, *, library='default'):
        return self._resolve_library(library).replay(manifest)

    def compare_records(self, dataset, other_dataset, *, Z=None, A=None, nuclide=None,
                        library='default', other_library=None,
                        fields=None, other_fields=None, limit=50):
        """Compare records from two configured libraries."""
        left = self._resolve_library(library)
        right = left if other_library is None else self._resolve_library(other_library)
        return left.compare_records(
            dataset, other_dataset, Z=Z, A=A, nuclide=nuclide, other=right, fields=fields,
            other_fields=other_fields, limit=limit,
        )

    def compare_chain(self, left_dataset, right_dataset, *, element,
                      library='default', other_library=None, left_field='Mth', right_field='Mth',
                      reference_dataset=None, reference_library=None, reference_field='Mexp'):
        """Return a cited mass-chain analysis using only configured libraries."""
        from .analysis import compare_chain

        left = self._resolve_library(library)
        right = left if other_library is None else self._resolve_library(other_library)
        reference = None if reference_library is None else self._resolve_library(reference_library)
        return compare_chain(
            left, left_dataset, right_dataset, element=element, other_library=right,
            left_field=left_field, right_field=right_field, reference_dataset=reference_dataset,
            reference_library=reference, reference_field=reference_field,
        ).as_dict()

    @staticmethod
    def contract():
        """Return the versioned, provider-neutral tool contract."""
        return deepcopy({
            'schema_version': TOOL_CONTRACT_VERSION,
            'max_result_bytes': _MAX_RESULT_BYTES,
            'error_schema': _object_schema({'error': _ERROR}, ['error']),
            'tools': [
                {'name': tool.name, 'aliases': [tool.alias], 'description': tool.description,
                 'input_schema': tool.input_schema, 'output_schema': tool.output_schema()}
                for tool in _TOOLS
            ],
        })

    @staticmethod
    def definitions(provider='portable', *, legacy_names=False):
        """Return schemas for a provider using qualified names by default."""
        if provider not in TOOL_SCHEMA_FORMATS:
            raise QueryError('invalid_arguments',
                             f'Choose a tool schema format from {", ".join(TOOL_SCHEMA_FORMATS)}.')
        definitions = []
        for tool in _TOOLS:
            base = {'name': tool.alias if legacy_names else tool.name, 'description': tool.description}
            portable = {**base, 'parameters': tool.input_schema}
            if provider in ('openai-responses', 'openai'):
                definition = {'type': 'function', **portable, 'strict': False}
            elif provider == 'openai-chat-completions':
                definition = {'type': 'function', 'function': {**portable, 'strict': False}}
            elif provider == 'anthropic':
                definition = {**base, 'input_schema': tool.input_schema}
            elif provider == 'mcp':
                definition = {**base, 'inputSchema': tool.input_schema,
                              'outputSchema': tool.output_schema(),
                              'annotations': {'readOnlyHint': True, 'openWorldHint': False}}
            else:
                definition = portable
            definitions.append(definition)
        return deepcopy(definitions)

    def call(self, name: str, arguments: dict):
        """Dispatch a tool call and return an object containing a result or error."""
        tool = self._tools.get(name) if isinstance(name, str) else None
        if tool is None:
            return {'error': {'code': 'unknown_tool', 'message': f'Unknown tool: {name}'}}
        handler = getattr(self, tool.alias)
        try:
            if not isinstance(arguments, dict):
                raise TypeError('Arguments must be an object.')
            unexpected = arguments.keys() - tool.input_schema['properties']
            if unexpected:
                raise TypeError(f'Unexpected parameter: {min(unexpected, key=str)!r}.')
            signature(handler).bind(**arguments)
        except TypeError as exc:
            return {'error': {'code': 'invalid_arguments', 'message': str(exc)}}
        try:
            result, size = _sized_result(handler, arguments)
            if tool.alias == 'query_records' and size > _MAX_RESULT_BYTES:
                source = result['result']['source']
                arguments = {**arguments, 'expected_sha256': source['sha256']}
                # Requery with a smaller limit so the citation, manifest and
                # continuation still describe the page actually returned.
                while size > _MAX_RESULT_BYTES and len(result['result']['records']) > 1:
                    arguments['limit'] = len(result['result']['records']) // 2
                    result, size = _sized_result(handler, arguments)
                    if result['result']['source'] != source:
                        raise QueryError('source_changed', 'Source changed while reducing the result page.')
        except QueryError as exc:
            return {'error': {'code': exc.code, 'message': str(exc)}}
        if size > _MAX_RESULT_BYTES:
            return _oversize_error(tool, arguments, size)
        return result


def _oversize_error(tool, arguments, size):
    details = {'encoded_bytes': size, 'max_bytes': _MAX_RESULT_BYTES}
    properties = tool.input_schema['properties']
    details['narrow_by'] = [key for key in ('fields', 'other_fields', 'energy', 'parity', 'spin')
                            if key in properties]
    retry = None
    if tool.alias == 'list_datasets' and arguments.get('detail') == 'full':
        retry = {**arguments, 'detail': 'summary'}
    elif tool.alias == 'get_records' and len(arguments['nuclides']) > 1:
        midpoint = len(arguments['nuclides']) // 2
        retry = {**arguments, 'nuclides': arguments['nuclides'][:midpoint]}
        details['remaining_nuclides'] = arguments['nuclides'][midpoint:]
    elif tool.alias in ('compare_records', 'get_records') and arguments.get('limit', 50) > 1:
        retry = {**arguments, 'limit': arguments.get('limit', 50) // 2}
    if retry is not None:
        details['retry'] = {'tool': tool.name, 'arguments': retry}
    return {'error': {'code': 'result_too_large',
                      'message': 'Request fewer records or restrict fields and slices.',
                      'details': details}}
