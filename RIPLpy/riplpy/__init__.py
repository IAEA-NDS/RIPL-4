

# Code version
__version__ = "1.0"

# Logging
import logging as _logging
import warnings as _warnings
from threading import Lock as _Lock
from dataclasses import fields as _dataclass_fields, is_dataclass as _is_dataclass

# Set up library-level logger with NullHandler (users can configure their own handlers)
logger = _logging.getLogger(__name__)
logger.addHandler(_logging.NullHandler())

# Local
from . import config as config
from .collections import *
from .collections import _integer_count, _plain_integer
from .db import ElementFiles as _ElementFiles
from .models import Models
from . import densities
from . import fission
from . import gamma
from . import levels
from . import masses
from . import optical
from . import resonances
from .library import RiplDataset, RiplLibrary, QueryError, dataset_catalog


# Supported RIPL sections
sections = ('densities', 'fission', 'gamma', 'levels', 'masses', 'optical', 'resonances')
_load_lock = _Lock()

# Public API surface (explicit for tooling, autodoc, and ML/AI introspection)
__all__ = [
    # Core types
    'Nuclide', 'Nucleus', 'Element', 'Elements', 'Models',
    'RiplDataset', 'RiplLibrary', 'QueryError', 'dataset_catalog',
    # Sections (submodules)
    'densities', 'fission', 'gamma', 'levels', 'masses', 'optical',
    'resonances', 'config', 'sections',
    # Configuration
    'set_path', 'get_path', 'get_version', 'load', 'missing_databases',
    # Discovery / introspection
    'in_ripl', 'in_sections', 'in_dbs', 'list_sections', 'list_databases',
    'list_nuclei', 'get_database', 'database_info',
    # Uniform ML/AI ingestion entry points
    'to_dataframe', 'to_records', 'iter_records', 'to_numpy',
    # Scalar convenience getters
    'get_mass', 'get_mass_entry', 'get_level_density', 'get_gdr',
    'get_resonance', 'get_fission_barrier',
    # Batch getters
    'get_masses', 'get_mass_entries', 'get_level_densities', 'get_gdrs',
    'get_resonances', 'get_fission_barriers',
    # Optical model
    'get_omp', 'list_omps', 'find_omp', 'get_deformation', 'get_deformations',
    'get_omp_reference',
]


def set_path(path: str, version: str | int | None = 'auto') -> None:
    """Set the RIPL database path.

    This is the recommended way to configure RIPLpy if the RIPL_LOCATION
    environment variable is not set.

    Args:
        path: Path to the RIPL database directory
        version: ``'auto'`` (default), ``'ripl3'``, or ``'ripl4'``. An explicit
            version is useful when a partial tree lacks detection markers.

    Raises:
        ValueError: If the path does not exist or is not a directory

    Examples:
        >>> import riplpy
        >>> riplpy.set_path('/path/to/RIPL-4')
        >>> riplpy.load()
    """
    config.set_path(path, version=version)


def get_path() -> str:
    """Get the current RIPL database path.

    Returns:
        The resolved RIPL path, or empty string if not configured

    Examples:
        >>> import riplpy
        >>> print(riplpy.get_path())
        '/usr/local/share/RIPL-4'
    """
    return config.get_path()


def get_version(directory: str = None) -> str | None:
    """Return the selected or detected RIPL version (``'ripl3'``/``'ripl4'``).

    Without a directory this describes the configured one, see get_path(). A
    ``load('/another/path')`` does not change the configured directory.
    """
    return config.get_version(directory)


def _parallel_load(section: str, directory: str = None) -> None:
   """Replace a section's data in either the serial or threaded loader."""
   if section in sections:
      module = globals()[section]
      for name in module.db():
         setattr(module.db, name, None)
      try:
         # Without the warning per section: _load_databases() gives one for all.
         getattr(module.load, '__wrapped__', module.load)(directory=directory)
      except Exception as exc:  # noqa: BLE001
         config.warn_not_loaded(section, exc)


def load(directory: str = None, quick: bool = False,
         version: str | int | None = None) -> None:
   """Load the entire RIPL database from a specified directory on the local machine.

   Args:
       directory: Path to the RIPL database. If not provided, uses the
                  configured path (from set_path(), RIPL_LOCATION env var,
                  ~/.riplpyrc, or auto-detected location).
       quick: If True, load the sections concurrently with a thread pool.
              The readers are I/O-bound, so this overlaps their file parsing
              while still populating the databases in this process.
       version: Optional explicit ``'ripl3'`` or ``'ripl4'`` selection. If
                omitted, the directory's contents determine the layout.

   Raises:
       ValueError: If no directory is provided and no path is configured, or
           the directory holds only files of a release other than ``version``.
       RiplFileNotFoundError: If the directory does not exist.

   Examples:
       >>> import riplpy
       >>> riplpy.load('/path/to/RIPL')  # Explicit path
       >>> # Or configure first, then load
       >>> riplpy.set_path('/path/to/RIPL')
       >>> riplpy.load()

   Note:
       A section whose backing data is absent (e.g. a legacy RIPL-3 layout, or
       a partial install) is skipped with a warning rather than aborting the
       whole load. Each call replaces the previously loaded data.

       Discrete levels and spin-dependent level densities have one file per
       element. It is read when that element is first used, so a damaged file
       is reported then.
   """
   with _load_lock:
      _load_databases(directory, quick, version)


def _load_databases(directory, quick, version):
   # An explicit directory is the authority for this load call. Clear a previous
   # set_path(..., version=...) selection and detect its layout.
   selected = 'auto' if version is None and directory is not None else version

   if directory is None:
      directory = config.get_path()
      if not directory:
         raise ValueError(
            "No RIPL directory specified and no path configured. "
            "Either pass a directory to load(), or configure the path first:\n"
            "  - riplpy.set_path('/path/to/RIPL')\n"
            "  - Set RIPL_LOCATION environment variable\n"
            "  - Create ~/.riplpyrc config file"
         )
   # Absent tables are skipped with a warning, but an absent directory means
   # nothing can be loaded at all.
   config.resolve_directory(directory)
   config.check_version(directory, selected)

   previous = config._ripl_version_override
   if selected is not None:
      config.set_version(selected)
   try:
      _load_sections(directory, quick)
   except BaseException:
      # Later reads must not use the release of a load that did not happen.
      config.set_version(previous)
      raise

   if len(config.detect_versions(directory)) > 1 and not config.release_is_explicit(directory):
      _warnings.warn(
         f"{directory} holds files of RIPL-3 and RIPL-4. RIPL-4 files are used where both exist, and RIPL-3 "
         "files for the rest. Pass version='ripl4' or version='ripl3' to use one release.",
         UserWarning, stacklevel=3,
      )

   # A database whose data file is absent is left empty (or None) so the rest
   # of RIPL still loads. Say so with a warning that is shown by default:
   # the per-file logging messages are invisible unless logging is set up.
   missing = missing_databases(directory=directory)
   if missing:
      from .exceptions import MissingDataWarning as _MissingDataWarning
      _warnings.warn(
         f"riplpy.load(): {len(missing)} database(s) are empty because their "
         f"data files were not found (or held no entries) under {directory}: "
         f"{', '.join(missing)}. Lookups in these databases will fail. "
         f"Call riplpy.missing_databases() to list them again.",
         _MissingDataWarning, stacklevel=3,
      )


def _load_sections(directory, quick):
   if quick:
      # Load sections concurrently with threads. The readers are I/O-bound
      # (parsing data files), so they release the GIL during file reads and
      # genuinely overlap. Threads share memory, so each section's db is
      # populated in this process -- a process pool would load into workers
      # and discard the results. Each section writes to its own module-level
      # db accessor, so there is no cross-thread contention.
      from concurrent.futures import ThreadPoolExecutor as _ThreadPoolExecutor
      with _ThreadPoolExecutor(max_workers=len(sections)) as _executor:
         _futures = [
            _executor.submit(_parallel_load, section, directory)
            for section in sections
         ]
         for _future in _futures:
            _future.result()  # surface unexpected (non-loader) exceptions
   else:
      for section in sections:
         _parallel_load(section, directory)


def missing_databases(directory: str = None) -> list:
   """List the loaded databases that hold no entries, as 'section.name'.

   A database is listed when it is None or has zero entries after loading.
   Databases that were introduced after the selected RIPL version are excluded
   because their absence is expected for that release.
   Databases a section skips on purpose (the heavy per-nucleus tables that
   load() only reads with include_heavy=True or include_paths=True) are not
   listed.

   Returns:
      Sorted list of names such as 'masses.frdm1995'. Empty if nothing is
      missing or nothing has been loaded yet.

   Examples:
      >>> riplpy.load()
      >>> riplpy.missing_databases()
      ['densities.bsfg', 'densities.ct', ...]
   """
   return sorted(f'{section}.{name}' for section in sections
                 for name in config.missing_in_section(globals()[section], directory))


def _nucleus_or_element(x):
   """Return a nuclide or element, resolving the selectors of the scalar getters."""
   if isinstance(x, (Element, NucleusBase)):
      return x
   if isinstance(x, str) and x.strip().isalpha():
      return Element(sym=x.strip())
   return Nuclide.parse(x)


def _database_contains_nucleus(db_obj, x) -> bool:
   """Match a nuclide or element against database keys and entry fields."""
   if x in db_obj.data:
      return True
   if isinstance(x, Element) and isinstance(db_obj.data, _ElementFiles):
      return bool(db_obj.data.element(x.Z))
   if isinstance(x, Element):
      for key, value in db_obj.data.items():
         candidates = value if isinstance(value, list) else (value,)
         if getattr(key, 'Z', None) == x.Z or key == x.Z:
            return True
         for entry in candidates:
            nucleus = getattr(entry, 'n', None)
            if getattr(nucleus, 'Z', getattr(entry, 'Z', None)) == x.Z:
               return True
   return False


def in_ripl(x: Nuclide | Element) -> bool:
   """Check if the given Nuclide (or Element) appears anywhere in the RIPL database. Returns True if so, False otherwise. 
      This method may only be used once riplpy.load() has been issued.

      Input:
         x [Nuclide | Element]: a Nuclide, an Element, or a name such as 'Pb-208' or 'Pb'

      Output:
         [bool]: True if x in RIPL, False otherwise

      Examples:
         (1) Check if input is in the RIPL database::
            $ import riplpy
            $ riplpy.load()
            $ n = riplpy.Nuclide(z=50, a=130)
            $ riplpy.in_ripl(n) # True
   """
   x = _nucleus_or_element(x)
   # Loop over each section of RIPL
   for section in sections:
      # Check the databases in this section
      for db in getattr(globals()[section], 'db')():
          db_obj = getattr(getattr(globals()[section], 'db'), db)
          if db_obj is None:
              # Section loader skipped this database (data file missing).
              continue
          if _database_contains_nucleus(db_obj, x):
              return True
   return False


def in_sections(x: Nuclide | Element) -> list:
   """Check if the given Nuclide (or Element) is in various sections of the RIPL database. Returns a list of sections where True. 
      This method may only be used once riplpy.load() has been issued.

      Input:
         x [Nuclide | Element]: a Nuclide, an Element, or a name such as 'Pb-208' or 'Pb'

      Output:
         [list]: A list of section names (as a string) x is in; empty otherwise

      Examples:
         (1) Return the section names that the input is in::
            $ import riplpy
            $ riplpy.load()
            $ n = riplpy.Nuclide(Z=46, a=119)
            $ riplpy.in_sections(n) # ['densities', 'gamma', 'levels', 'masses']
   """
   
   _sections = []
   x = _nucleus_or_element(x)
   # Loop over each section of RIPL
   for section in sections:
      # Check the databases in this section
      for db in getattr(globals()[section], 'db')():
          db_obj = getattr(getattr(globals()[section], 'db'), db)
          if db_obj is None:
              continue
          if _database_contains_nucleus(db_obj, x):
              _sections.append(section)
              break
   return _sections


def in_dbs(x: Nuclide | Element) -> list:
   """Check if the given Nuclide (or Element) is in various databases of RIPL. Returns a list of database names where the object can be found.
      This method may only be used once riplpy.load() has been issued.

      Input:
         x [Nuclide | Element]: a Nuclide, an Element, or a name such as 'Pb-208' or 'Pb'

      Output:
         [list]: A list of tuples that includes the section name (as a string) and the database name (as a string) that x is in; empty otherwise
   """
   dbs = []
   x = _nucleus_or_element(x)
   # Loop over each section of RIPL
   for section in sections:
      # Check the databases in this section
      for db in getattr(globals()[section], 'db')():
          db_obj = getattr(getattr(globals()[section], 'db'), db)
          if db_obj is None:
              continue
          if _database_contains_nucleus(db_obj, x):
              dbs.append((section, db))
   return dbs


def list_sections() -> list:
    """List all available RIPL sections.

    Returns:
        List of section names (strings)

    Examples:
        >>> riplpy.list_sections()
        ['densities', 'fission', 'gamma', 'levels', 'masses', 'optical', 'resonances']
    """
    return list(sections)


def list_databases(section: str = None, include_empty: bool = True) -> list | dict:
    """List database names, optionally filtered by section.

    Args:
        section: Section name to filter by (e.g., 'masses', 'densities').
                 If None, returns a dict of all sections and their databases.
        include_empty: If True (default), list every database name, including
                 databases that hold no entries: those whose data file is
                 missing from this RIPL release (see missing_databases()) and
                 the heavy tables load() skips unless asked. If False, list
                 only databases that hold at least one entry.

    Returns:
        If section is provided: List of database names in that section
        If section is None: Dict mapping section names to lists of database names
        Names are in alphabetical order.

    Examples:
        >>> riplpy.list_databases('masses')
        ['ame20', 'bskg3', 'd1m', 'frdm1995', 'frdm2012', ...]
        >>> riplpy.list_databases()
        {'densities': ['bsfg', 'bsk14_comb', ...], 'masses': ['ame20', ...], ...}
        >>> riplpy.list_databases('masses', include_empty=False)
        ['ame20', 'bskg3', 'd1m', 'deformations', 'frdm2012', ...]

    Raises:
        ValueError: If the section name is not recognized

    Note:
        Databases must be loaded first via riplpy.load() for this to return results.
    """
    def _names(sec):
        accessor = getattr(globals()[sec], 'db')
        names = list(accessor())
        if include_empty:
            return names
        return [name for name in names if getattr(accessor, name)]

    if section is not None:
        if section not in sections:
            raise ValueError(f"Unknown section '{section}'. Available: {list(sections)}")
        return _names(section)

    # Return all sections
    return {sec: _names(sec) for sec in sections}


def list_nuclei(database: str, section: str = None) -> list:
    """List all nuclei available in a specific database.

    Args:
        database: Database name (e.g., 'ame20', 'bsfg'). Can also use
                  'section.database' format (e.g., 'masses.ame20').
        section: Section name. Required if database name is ambiguous
                 across sections, optional if using 'section.database' format.

    Returns:
        List of Nuclide objects available in the database

    Examples:
        >>> riplpy.list_nuclei('ame20')  # Unambiguous
        [Nuclide(Z=1, A=1), Nuclide(Z=1, A=2), ...]
        >>> riplpy.list_nuclei('masses.ame20')  # Explicit section
        [Nuclide(Z=1, A=1), Nuclide(Z=1, A=2), ...]
        >>> riplpy.list_nuclei('ct', section='densities')  # Disambiguate
        [Nuclide(Z=11, A=24), ...]

    Raises:
        ValueError: If the database is not found or is ambiguous

    Note:
        Databases must be loaded first via riplpy.load() for this to return results.
    """
    # Handle 'section.database' format
    if '.' in database:
        parts = database.split('.', 1)
        section = parts[0]
        database = parts[1]

    # If section is specified, use it directly
    if section is not None:
        if section not in sections:
            raise ValueError(f"Unknown section '{section}'. Available: {list(sections)}")
        module = globals()[section]
        db_accessor = getattr(module, 'db')
        if not db_accessor.has(database):
            available = list(db_accessor())
            raise ValueError(f"Database '{database}' not found in section '{section}'. Available: {available}")
        db = getattr(db_accessor, db_accessor.resolve(database))
        if db is None:
            raise ValueError(f"Database '{section}.{database}' is unavailable (not loaded or data file missing)")
        return list(db.data.keys())

    # Search all sections for the database
    found_in = []
    for sec in sections:
        module = globals()[sec]
        db_accessor = getattr(module, 'db')
        if db_accessor.has(database):
            found_in.append(sec)

    if len(found_in) == 0:
        raise ValueError(f"Database '{database}' not found in any section")
    elif len(found_in) > 1:
        raise ValueError(f"Database '{database}' is ambiguous, found in sections: {found_in}. "
                         f"Please specify section, e.g., list_nuclei('{found_in[0]}.{database}')")

    # Unambiguous - return the nuclei
    module = globals()[found_in[0]]
    db_accessor = getattr(module, 'db')
    db = getattr(db_accessor, db_accessor.resolve(database))
    if db is None:
        raise ValueError(f"Database '{found_in[0]}.{database}' is unavailable (not loaded or data file missing)")
    return list(db.data.keys())


def get_database(database: str, section: str = None) -> object:
    """Get a database object by name.

    Args:
        database: Database name (e.g., 'ame20', 'bsfg'). Can also use
                  'section.database' format (e.g., 'masses.ame20').
        section: Section name. Required if database name is ambiguous
                 across sections, optional if using 'section.database' format.

    Returns:
        The database object

    Examples:
        >>> db = riplpy.get_database('ame20')
        >>> db = riplpy.get_database('masses.ame20')
        >>> db = riplpy.get_database('ct', section='levels')

    Raises:
        ValueError: If the database is not found or is ambiguous

    Note:
        Databases must be loaded first via riplpy.load() for this to return results.
    """
    # Handle 'section.database' format
    if '.' in database:
        parts = database.split('.', 1)
        section = parts[0]
        database = parts[1]

    # If section is specified, use it directly
    if section is not None:
        if section not in sections:
            raise ValueError(f"Unknown section '{section}'. Available: {list(sections)}")
        module = globals()[section]
        db_accessor = getattr(module, 'db')
        if not db_accessor.has(database):
            available = list(db_accessor())
            raise ValueError(f"Database '{database}' not found in section '{section}'. Available: {available}")
        return getattr(db_accessor, db_accessor.resolve(database))

    # Search all sections for the database
    found_in = []
    for sec in sections:
        module = globals()[sec]
        db_accessor = getattr(module, 'db')
        if db_accessor.has(database):
            found_in.append(sec)

    if len(found_in) == 0:
        raise ValueError(f"Database '{database}' not found in any section")
    elif len(found_in) > 1:
        raise ValueError(f"Database '{database}' is ambiguous, found in sections: {found_in}. "
                         f"Please specify section, e.g., get_database('{found_in[0]}.{database}')")

    # Unambiguous - return the database
    module = globals()[found_in[0]]
    db_accessor = getattr(module, 'db')
    return getattr(db_accessor, db_accessor.resolve(database))


def _fallback_database_schema(db) -> dict:
    """Infer schema for loaded database objects outside the Database base."""
    data = getattr(db, 'data', {})
    sample = next(iter(data.items()), None)
    key_type = None
    key_fields = []
    fields = {}
    entry_type = None
    if sample is not None:
        key, entry = sample
        key_type = type(key).__name__
        if hasattr(key, 'Z') and hasattr(key, 'N'):
            key_fields = ['Z', 'N'] + (['m'] if hasattr(key, 'm') else [])
        elif hasattr(key, 'Z'):
            key_fields = ['Z']
        elif _is_dataclass(key) and not isinstance(key, type):
            key_fields = [field.name for field in _dataclass_fields(key)]
        elif isinstance(key, tuple):
            key_fields = list(range(len(key)))

        entry_type = type(entry).__name__
        if hasattr(entry, 'as_dict'):
            mapping = entry.as_dict
        elif _is_dataclass(entry) and not isinstance(entry, type):
            mapping = {field.name: getattr(entry, field.name)
                       for field in _dataclass_fields(entry)}
        elif isinstance(entry, dict):
            mapping = entry
        else:
            mapping = vars(entry) if hasattr(entry, '__dict__') else {}
        descriptions = getattr(type(entry), '_field_info', None) or {}
        for name, value in mapping.items():
            fields[name] = {
                'type': type(value).__name__,
                'sample_type': type(value).__name__,
                'description': descriptions.get(name, ''),
            }
            shape = getattr(value, 'shape', None)
            if shape is not None:
                fields[name]['sample_shape'] = list(shape)
            elif isinstance(value, (list, tuple)):
                fields[name]['sample_shape'] = [len(value)]

    module_name = type(db).__module__
    if module_name.startswith('riplpy.'):
        module_name = module_name[7:]
    return {
        'database_type': module_name,
        'entry_type': entry_type,
        'key_type': key_type,
        'key_fields': key_fields,
        'fields': fields,
        'capabilities': {},
    }


def database_info(database: str, section: str = None) -> dict:
    """Describe a registered database's availability, schema, and I/O.

    Databases are registered when their section loader runs. A known database
    can therefore be reported as ``deferred`` (skipped by default), ``missing``
    (no data object was loaded), ``empty``, or ``loaded``.

    Args:
        database: Database name or ``'section.database'``.
        section: Optional section when a name is ambiguous.

    Returns:
        A dictionary with status, entry count, read/write support, schema, and
        loader hints. Read/write capability is ``None`` when no database object
        exists to inspect.

    Raises:
        ValueError: If the database is unregistered, unknown, or ambiguous.
    """
    if '.' in database:
        section, database = database.split('.', 1)

    if section is not None:
        if section not in sections:
            raise ValueError(f"Unknown section '{section}'. Available: {list(sections)}")
        candidates = [section] if getattr(globals()[section], 'db').has(database) else []
    else:
        candidates = [sec for sec in sections
                      if getattr(globals()[sec], 'db').has(database)]

    if not candidates:
        raise ValueError(
            f"Database '{database}' is not registered. Load its section first "
            "with riplpy.load() or the section loader."
        )
    if len(candidates) > 1:
        raise ValueError(
            f"Database '{database}' is ambiguous, found in sections: {candidates}. "
            "Please specify section."
        )

    section = candidates[0]
    module = globals()[section]
    accessor = getattr(module, 'db')
    canonical_name = accessor.resolve(database)
    db = getattr(accessor, canonical_name)
    deferred = canonical_name in getattr(module, '_deferred', ())

    if db is None:
        status = 'deferred' if deferred else 'missing'
        schema = None
        capabilities = {'readable': None, 'writable': None,
                        'reader': None, 'writer': None}
        entries = None
        if deferred:
            option = {'gamma': 'include_heavy=True',
                      'masses': 'include_heavy=True',
                      'fission': 'include_paths=True'}.get(section)
            args = f", {option}" if option else ''
            loaders = [f"riplpy.{section}.load(directory=...{args})"]
        else:
            loaders = [f"riplpy.{section}.load(directory=...)"]
    else:
        entries = len(db.data)
        status = 'loaded' if entries else 'empty'
        schema_method = getattr(db, 'schema', None)
        schema = schema_method() if callable(schema_method) else _fallback_database_schema(db)
        capabilities_method = getattr(db, 'capabilities', None)
        if callable(capabilities_method):
            capabilities = capabilities_method()
        else:
            from .db import Database as _Database
            cls = type(db)
            writer = getattr(cls, 'writer', None)
            save_method = getattr(cls, 'save', None)
            save_override = save_method is not None and (
                not isinstance(db, _Database) or save_method is not _Database.save
            )
            capabilities = {
                'reader': getattr(cls, 'reader', None) is not None,
                'writer': writer is not None or save_override,
                'readable': getattr(cls, 'reader', None) is not None,
                'writable': writer is not None or save_override,
                'iter_entries': False,
                'iter_records': False,
            }
        try:
            import importlib as _importlib
            data_module = _importlib.import_module(type(db).__module__)
            loader_names = sorted(
                name for name, value in vars(data_module).items()
                if name.startswith('load') and callable(value)
            )
            loaders = [f"{data_module.__name__}.{name}" for name in loader_names]
            if not loaders:
                loaders = [f"riplpy.{section}.load"]
        except (ImportError, AttributeError):
            loaders = [f"riplpy.{section}.load"]
        capabilities['readable'] = (
            capabilities.get('readable', False) or bool(loaders)
        )
        if isinstance(schema, dict):
            schema['capabilities'] = capabilities

    return {
        'section': section,
        'name': canonical_name,
        'status': status,
        'loaded': db is not None,
        'entries': entries,
        'readable': capabilities.get('readable'),
        'writable': capabilities.get('writable'),
        'capabilities': capabilities,
        'schema': schema,
        'loaders': loaders,
    }


def to_dataframe(database: str, section: str = None, *, all_fits: bool = True) -> "pandas.DataFrame":
    """Return a loaded database as a pandas DataFrame.

    A single uniform ML-ingestion entry point: every section's databases —
    scalar or array/spectral — flatten to a tidy DataFrame with the nuclide
    Z/A/symbol columns first. Array fields are kept as native Python lists so
    downstream code can consume them directly.

    Args:
        database: Database name or 'section.database' (e.g. 'masses.ame20',
                  'gamma.experiment_slo', 'fission.bskg3').
        section: Optional section name if the database name is ambiguous.
        all_fits: Include all source fits. Pass False to export only primary fits.

    Returns:
        pandas.DataFrame of the flattened entries.

    Raises:
        ValueError: If the database is unknown/ambiguous, or is not loaded
            (call riplpy.load() or the section/per-element loader first).

    Examples:
        >>> riplpy.load()
        >>> df = riplpy.to_dataframe('masses.ame20')
        >>> df = riplpy.to_dataframe('fission.bskg3')

    Note:
        Databases must be loaded first (riplpy.load(), the section load(), or
        a per-element/per-nucleus helper for the heavy array datasets).
    """
    db = get_database(database, section)
    if db is None:
        raise ValueError(
            f"Database '{database}' is not loaded (it may be a RIPL-3 legacy "
            f"product absent from this release, or a heavy dataset not yet "
            f"loaded). Load it first via riplpy.load() or the per-element "
            f"loader."
        )
    return db.to_dataframe(all_fits=all_fits)


def to_records(database: str, section: str = None, *, all_fits: bool = True) -> list:
    """Return a loaded database as a list of serialized entry dictionaries.

    Like :func:`to_dataframe` but returns plain JSON-serializable records
    (Nuclide objects become ``{'Z','A','symbol'}``; arrays stay lists) — a
    uniform, dependency-free ML/AI ingestion format.

    Args:
        database: Database name or 'section.database'.
        section: Optional section name if ambiguous.
        all_fits: Include all source fits. Pass False to export only primary fits.

    Returns:
        list[dict]: One serialized record per entry (per dataset for the
        list-valued PSF database).

    Raises:
        ValueError: If the database is unknown/ambiguous or not loaded.
    """
    db = get_database(database, section)
    if db is None:
        raise ValueError(
            f"Database '{database}' is not loaded (RIPL-3 legacy or a heavy "
            f"dataset not yet loaded). Load it first."
        )
    return db.to_list(all_fits=all_fits)


def iter_records(database: str, section: str = None, flatten: bool = False, *, all_fits: bool = True):
    """Iterate over a loaded database's records without making a full list.

    Args:
        database: Database name or ``'section.database'``.
        section: Optional section name if the database name is ambiguous.
        flatten: If True, yield tabular records with dotted field names.
        all_fits: Include all source fits. Pass False to export only primary fits.

    This streams records from the in-memory database. It avoids a second
    full-size export list but does not lazily parse the original RIPL files.
    """
    db = get_database(database, section)
    if db is None:
        raise ValueError(
            f"Database '{database}' is not loaded (it may be deferred or "
            "absent from this RIPL release). Load it first."
        )
    yield from db.iter_records(flatten=flatten, all_fits=all_fits)


def to_numpy(database: str, section: str = None, structured: bool = True, *, all_fits: bool = True):
    """Return a loaded database as a numpy array for ML/AI pipelines.

    A uniform numpy ingestion entry point parallel to :func:`to_dataframe`.

    Args:
        database: Database name or 'section.database' (e.g. 'masses.ame20',
                  'gamma.experiment_slo', 'fission.bskg3_barriers').
        section: Optional section name if the database name is ambiguous.
        structured: If True (default), return a numpy structured (record)
            array with every column preserved (Z/A/symbol first). If False,
            return ``(X, columns)`` where ``X`` is a dense float64 feature
            matrix of the numeric columns only.
        all_fits: Include all source fits. Pass False to export only primary fits.

    Returns:
        numpy.ndarray when ``structured`` is True; otherwise a
        ``(numpy.ndarray, list[str])`` tuple.

    Raises:
        ValueError: If the database is unknown/ambiguous or not loaded.
        ImportError: If numpy is not installed (pip install 'riplpy[numpy]').

    Examples:
        >>> arr = riplpy.to_numpy('masses.ame20')
        >>> X, cols = riplpy.to_numpy('masses.ame20', structured=False)
    """
    db = get_database(database, section)
    if db is None:
        raise ValueError(
            f"Database '{database}' is not loaded (RIPL-3 legacy or a heavy "
            f"dataset not yet loaded). Load it first."
        )
    return db.to_numpy(structured=structured, all_fits=all_fits)


def _resolve_nucleus(Z_or_nuclide, A=None) -> Nuclide:
    """Resolve input to a Nuclide object.

    Accepts a Nuclide.parse selector or separate element and mass arguments.
    """
    if A is None:
        return Nuclide.parse(Z_or_nuclide)
    if isinstance(Z_or_nuclide, (NucleusBase, dict, tuple, list)):
        raise ValueError('A complete nuclide selector takes no second positional argument. '
                         'Pass the model or wave by keyword.')
    try:
        mass_number = _integer_count('A', A)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError('Mass number A must be an integer. Pass the model or wave by keyword.') from exc
    if isinstance(Z_or_nuclide, str):
        element = Z_or_nuclide.strip()
        return Nuclide.parse((int(element) if element.isdigit() else element, mass_number))
    try:
        proton_number = _integer_count('Z', Z_or_nuclide)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError('Proton number Z must be an integer or an element symbol.') from exc
    return Nuclide.parse((proton_number, mass_number))


def get_mass(Z_or_nuclide, A: int = None, model: str = 'ame20') -> float:
    """Get the mass excess for a nucleus from a specified mass model.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        model: Mass model to use. Options: 'ame20', 'frdm12', 'frdm95',
               'hfb14', 'hfb27', 'bskg3', 'd1m'. Default: 'ame20'

    Returns:
        Mass excess in MeV, or None if the table lists the nucleus without one.
        The theoretical tables do so for about 100 light nuclei.

    Examples:
        >>> riplpy.get_mass(82, 208)  # Using Z, A
        -21.749
        >>> riplpy.get_mass(Nuclide(Z=82, A=208), model='frdm12')
        -20.920

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If the nucleus is not in the database
    """
    n = _resolve_nucleus(Z_or_nuclide, A)

    if model not in masses.MASS_MODELS:
        raise ValueError(f"Unknown mass model '{model}'. Available: {list(masses.MASS_MODELS.keys())}")

    db_name, field = masses.MASS_MODELS[model]
    db = getattr(masses.db, db_name, None)
    if db is None:
        from riplpy.exceptions import NucleusNotFoundError
        raise NucleusNotFoundError(
            f"Mass model '{model}' database not loaded. Call riplpy.masses.load() "
            "or use RiplLibrary.open().dataset() for an on-demand lookup."
        )
    entry = db.get(n)
    return getattr(entry, field)


def get_mass_entry(Z_or_nuclide, A: int = None, model: str = 'ame20') -> object:
    """Get the full mass entry for a nucleus from a specified mass model.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        model: Mass model to use. Options: 'ame20', 'frdm12', 'frdm95',
               'hfb14', 'hfb27', 'bskg3', 'd1m'. Default: 'ame20'

    Returns:
        Entry object with all available mass data for that model

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If the nucleus is not in the database
    """
    n = _resolve_nucleus(Z_or_nuclide, A)

    if model not in masses.MASS_MODELS:
        raise ValueError(f"Unknown mass model '{model}'. Available: {list(masses.MASS_MODELS.keys())}")

    db_name, _ = masses.MASS_MODELS[model]
    db = getattr(masses.db, db_name, None)

    if db is None:
        from riplpy.exceptions import NucleusNotFoundError
        raise NucleusNotFoundError(
            f"Mass model '{model}' database not loaded. Call riplpy.masses.load() "
            "or use RiplLibrary.open().dataset() for an on-demand lookup."
        )
    return db.get(n)


def get_level_density(Z_or_nuclide, A: int = None, model: str = 'egsm') -> object:
    """Get level density parameters for a nucleus from a specified model.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        model: Level density model. RIPL-4 options: 'egsm', 'egsm_norm',
               'bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb'. RIPL-3
               legacy options (full RIPL distribution only): 'bsfg', 'ct',
               'hfb'. Default: 'egsm'

    Returns:
        Entry object containing level density parameters (model-dependent fields)

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If the nucleus is not in the database
    """
    n = _resolve_nucleus(Z_or_nuclide, A)

    if model not in densities.LEVEL_DENSITY_MODELS:
        raise ValueError(f"Unknown level density model '{model}'. Available: {list(densities.LEVEL_DENSITY_MODELS.keys())}")

    from riplpy.exceptions import NucleusNotFoundError
    db = getattr(densities.db, densities.LEVEL_DENSITY_MODELS[model], None)

    if db is None:
        raise NucleusNotFoundError(
            f"Level density model '{model}' database not loaded (data file missing)"
        )
    return db.get(_level_density_key(n, model))


def _level_density_key(n, model: str) -> object:
    """Return the lookup key of a level-density model for a nuclide.

    The EGSM normalization table holds one factor per element, so it is keyed
    by element. Every other model is keyed by nuclide.
    """
    return collections.Element(Z=n.Z) if model == 'egsm_norm' else n


def _gdr_database(model: str):
    """Return the GDR database for ``model``, resolving 'auto'.

    'auto' is 'theory' when the RIPL-3 theoretical table is loaded, and
    'smlo' otherwise (every RIPL-4 install). One model is used for the whole
    call; there is no per-nucleus fallback between tables.
    """
    from riplpy.exceptions import NucleusNotFoundError

    model = getattr(model, 'value', model)
    if model == 'auto':
        theory = getattr(gamma.db, 'theory_gdr', None)
        model = 'theory' if theory is not None and len(theory) > 0 else 'smlo'

    if model not in gamma.GDR_MODELS:
        raise ValueError(
            f"Unknown GDR model '{model}'. Available: "
            f"{['auto'] + list(gamma.GDR_MODELS.keys())}"
        )

    db = getattr(gamma.db, gamma.GDR_MODELS[model], None)
    if db is None or len(db) == 0:
        raise NucleusNotFoundError(
            f"GDR model '{model}' database ({gamma.GDR_MODELS[model]}) is not "
            f"loaded or its data file is missing"
        )
    return db


def get_gdr(Z_or_nuclide, A: int = None, model: str = 'auto') -> object:
    """Get Giant Dipole Resonance (GDR) parameters for a nucleus.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        model: GDR parameter source. Options:
               'smlo' / 'slo' -- RIPL-4 experiment + systematics tables (8980
               nuclei); entry.In is 1 for a recommended experimental value
               and 0 for a systematics value.
               'exp_smlo' / 'exp_slo' -- RIPL-4 recommended experimental fits
               only (163 nuclei), with uncertainties and fitted energy range.
               'theory' -- RIPL-3 theoretical table (full RIPL-3 distribution
               only).
               'auto' (default) -- 'theory' if that table is loaded, else
               'smlo'.
               The entry fields differ between tables (e.g. E1/W1 in the
               systematics and theory tables, Er1/Wr1 in the experimental
               fits).

    Returns:
        Entry object containing GDR parameters

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If the model's database is not loaded, or the
            nucleus is not in it

    Examples:
        >>> riplpy.get_gdr(82, 208)                    # SMLO on RIPL-4
        >>> riplpy.get_gdr(82, 208, model='exp_smlo')  # measured fit only
    """
    n = _resolve_nucleus(Z_or_nuclide, A)
    return _gdr_database(model).get(n)


def get_resonance(Z_or_nuclide, A: int = None, wave: str = 's') -> object:
    """Get resonance parameters for a nucleus.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        wave: Resonance type - 's' (s-wave) or 'p' (p-wave). Default: 's'

    Returns:
        Entry object containing resonance parameters

    Raises:
        ValueError: If the wave type is not recognized
        RiplFileNotFoundError: If the resonance database was skipped at load
            time (e.g. legacy RIPL-3 layout or a partial install)
        NucleusNotFoundError: If the nucleus is not in the database
    """
    from riplpy.exceptions import RiplFileNotFoundError

    n = _resolve_nucleus(Z_or_nuclide, A)

    if wave == 's':
        wave_db = getattr(resonances.db, 'swave', None)
    elif wave == 'p':
        wave_db = getattr(resonances.db, 'pwave', None)
    else:
        raise ValueError(f"Unknown wave type '{wave}'. Available: 's', 'p'")

    if wave_db is None:
        raise RiplFileNotFoundError(
            f"The {wave}-wave resonance database is not loaded. Call "
            "riplpy.resonances.load() or use RiplLibrary.open().dataset() "
            "for an on-demand lookup."
        )
    return wave_db.get(n)


def get_fission_barrier(Z_or_nuclide, A: int = None, model: str = 'empirical') -> object:
    """Get fission barrier parameters for a nucleus.

    Args:
        Z_or_nuclide: A Nuclide.parse selector, or an element when A is supplied.
        A: Mass number when supplying the element separately.
        model: Barrier model. Options: 'empirical', 'empirical_new', 'empire',
               'hfb', 'bskg3'. Default: 'empirical'

    Returns:
        Entry object containing fission barrier parameters

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If the nucleus is not in the database
    """
    n = _resolve_nucleus(Z_or_nuclide, A)

    if model not in fission.BARRIER_MODELS:
        raise ValueError(f"Unknown fission barrier model '{model}'. Available: {list(fission.BARRIER_MODELS.keys())}")

    from riplpy.exceptions import NucleusNotFoundError
    db = getattr(fission.db, fission.BARRIER_MODELS[model], None)

    if db is None:
        raise NucleusNotFoundError(
            f"Fission barrier model '{model}' database not loaded (data file missing)"
        )
    return db.get(n)


def _normalize_nuclei_list(nuclei: list) -> list:
    """Resolve the selectors accepted by the scalar getters.

    Raises:
        ValueError: If ``nuclei`` is one nuclide. A pair such as (82, 208) would
            otherwise be read as two ZA codes, both with Z = 0.
    """
    single = isinstance(nuclei, (str, int, NucleusBase)) or (
        isinstance(nuclei, dict) and not {'Z', 'sym'}.isdisjoint(nuclei))
    if isinstance(nuclei, (tuple, list)) and len(nuclei) == 2:
        first, second = nuclei
        first, second = _plain_integer(first), _plain_integer(second)
        single = single or (type(second) is int and second < 1000 and (
            type(first) is int and first < 1000 or isinstance(first, str) and first.strip().isalpha()))
    if single:
        raise ValueError(f'Pass a list of nuclides, such as [(82, 208)], not the single nuclide {nuclei!r}.')
    result = []
    for item in nuclei:
        if type(item) in (tuple, list) and len(item) == 2:
            result.append(_resolve_nucleus(item[0], item[1]))
        else:
            result.append(_resolve_nucleus(item))
    return result


def get_masses(nuclei: list, model: str = 'ame20', skip_missing: bool = False) -> dict:
    """Get mass excess values for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        model: Mass model to use. Options: 'ame20', 'frdm12', 'frdm95',
               'hfb14', 'hfb27', 'bskg3', 'd1m'. Default: 'ame20'
        skip_missing: If True, skip nuclei not in the database.
                      If False (default), raise NucleusNotFoundError.

    Returns:
        Dictionary mapping Nuclide -> mass excess (MeV)

    Examples:
        >>> nuclei = [Nuclide(Z=82, A=208), 'Pb-206', (82, 204)]
        >>> masses = riplpy.get_masses(nuclei, model='ame20')
        >>> masses[Nuclide(Z=82, A=208)]
        -21.749

        >>> # Using tuples for convenience
        >>> masses = riplpy.get_masses([(26, 56), (28, 58), (50, 120)])

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    if model not in masses.MASS_MODELS:
        raise ValueError(f"Unknown mass model '{model}'. Available: {list(masses.MASS_MODELS.keys())}")

    db_name, field = masses.MASS_MODELS[model]
    db = getattr(masses.db, db_name, None)

    if db is None:
        from riplpy.exceptions import NucleusNotFoundError
        if skip_missing:
            return {}
        raise NucleusNotFoundError(
            f"Mass model '{model}' database not loaded (data file missing)"
        )

    result = {}

    for n in nuclide_list:
        try:
            entry = db.get(n)
            result[n] = getattr(entry, field)
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise
            # skip_missing=True: just don't include in results

    return result


def get_mass_entries(nuclei: list, model: str = 'ame20', skip_missing: bool = False) -> dict:
    """Get full mass entries for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        model: Mass model to use. Options: 'ame20', 'frdm12', 'frdm95',
               'hfb14', 'hfb27', 'bskg3', 'd1m'. Default: 'ame20'
        skip_missing: If True, skip nuclei not in the database.
                      If False (default), raise NucleusNotFoundError.

    Returns:
        Dictionary mapping Nuclide -> Entry object

    Examples:
        >>> nuclei = [(82, 208), (82, 206), (82, 204)]
        >>> entries = riplpy.get_mass_entries(nuclei)
        >>> entries[Nuclide(Z=82, A=208)].Mexp
        -21.749

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    if model not in masses.MASS_MODELS:
        raise ValueError(f"Unknown mass model '{model}'. Available: {list(masses.MASS_MODELS.keys())}")

    db_name, _ = masses.MASS_MODELS[model]
    db = getattr(masses.db, db_name, None)

    if db is None:
        if skip_missing:
            return {}
        raise NucleusNotFoundError(
            f"Mass model '{model}' database not loaded (data file missing)"
        )

    result = {}

    for n in nuclide_list:
        try:
            result[n] = db.get(n)
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise

    return result


def get_level_densities(nuclei: list, model: str = 'egsm', skip_missing: bool = False) -> dict:
    """Get level density parameters for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        model: Level density model. RIPL-4 options: 'egsm', 'egsm_norm',
               'bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb'. RIPL-3
               legacy options (full RIPL distribution only): 'bsfg', 'ct',
               'hfb'. Default: 'egsm'
        skip_missing: If True, skip nuclei not in the database.
                      If False (default), raise NucleusNotFoundError.

    Returns:
        Dictionary mapping Nuclide -> Entry object

    Examples:
        >>> nuclei = [(11, 24), (12, 26), (13, 28)]
        >>> densities = riplpy.get_level_densities(nuclei, model='egsm')

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    if model not in densities.LEVEL_DENSITY_MODELS:
        raise ValueError(f"Unknown level density model '{model}'. Available: {list(densities.LEVEL_DENSITY_MODELS.keys())}")

    db = getattr(densities.db, densities.LEVEL_DENSITY_MODELS[model], None)

    if db is None:
        if skip_missing:
            return {}
        raise NucleusNotFoundError(
            f"Level density model '{model}' database not loaded (data file missing)"
        )

    result = {}

    for n in nuclide_list:
        try:
            result[n] = db.get(_level_density_key(n, model))
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise

    return result


def get_gdrs(nuclei: list, *, model: str = 'auto', skip_missing: bool = False) -> dict:
    """Get Giant Dipole Resonance (GDR) parameters for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        skip_missing: If True, skip nuclei not in the database, and return
                      an empty dict if the model's database is not loaded.
                      If False (default), raise NucleusNotFoundError.
        model: GDR parameter source, as for get_gdr(). Default: 'auto'

    Returns:
        Dictionary mapping Nuclide -> Entry object

    Examples:
        >>> nuclei = [(82, 208), (50, 120), (28, 58)]
        >>> gdrs = riplpy.get_gdrs(nuclei)
        >>> measured = riplpy.get_gdrs(nuclei, model='exp_smlo', skip_missing=True)

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    result = {}

    try:
        db = _gdr_database(model)
    except NucleusNotFoundError:
        if skip_missing:
            return result
        raise

    for n in nuclide_list:
        try:
            result[n] = db.get(n)
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise

    return result


def get_resonances(nuclei: list, wave: str = 's', skip_missing: bool = False) -> dict:
    """Get resonance parameters for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        wave: Resonance type - 's' (s-wave) or 'p' (p-wave). Default: 's'
        skip_missing: If True, skip nuclei not in the database.
                      If False (default), raise NucleusNotFoundError.

    Returns:
        Dictionary mapping Nuclide -> Entry object

    Examples:
        >>> nuclei = [(82, 208), (50, 120)]
        >>> resonances = riplpy.get_resonances(nuclei, wave='s')

    Raises:
        ValueError: If the wave type is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    if wave == 's':
        db = getattr(resonances.db, 'swave', None)
    elif wave == 'p':
        db = getattr(resonances.db, 'pwave', None)
    else:
        raise ValueError(f"Unknown wave type '{wave}'. Available: 's', 'p'")

    if db is None:
        from riplpy.exceptions import RiplFileNotFoundError
        if skip_missing:
            return {}
        raise RiplFileNotFoundError(
            f"The {wave}-wave resonance database is not loaded (data file missing)"
        )

    result = {}

    for n in nuclide_list:
        try:
            result[n] = db.get(n)
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise

    return result


def get_fission_barriers(nuclei: list, model: str = 'empirical', skip_missing: bool = False) -> dict:
    """Get fission barrier parameters for multiple nuclei.

    Args:
        nuclei: List of selectors accepted by Nuclide.parse.
        model: Barrier model. Options: 'empirical', 'empirical_new', 'empire',
               'hfb', 'bskg3'. Default: 'empirical'
        skip_missing: If True, skip nuclei not in the database.
                      If False (default), raise NucleusNotFoundError.

    Returns:
        Dictionary mapping Nuclide -> Entry object

    Examples:
        >>> nuclei = [(92, 235), (92, 238), (94, 239)]
        >>> barriers = riplpy.get_fission_barriers(nuclei, model='hfb')

    Raises:
        ValueError: If the model is not recognized
        NucleusNotFoundError: If a nucleus is not found and skip_missing=False
    """
    from riplpy.exceptions import NucleusNotFoundError

    nuclide_list = _normalize_nuclei_list(nuclei)
    if model not in fission.BARRIER_MODELS:
        raise ValueError(f"Unknown fission barrier model '{model}'. Available: {list(fission.BARRIER_MODELS.keys())}")

    db = getattr(fission.db, fission.BARRIER_MODELS[model], None)

    if db is None:
        if skip_missing:
            return {}
        raise NucleusNotFoundError(
            f"Fission barrier model '{model}' database not loaded (data file missing)"
        )

    result = {}

    for n in nuclide_list:
        try:
            result[n] = db.get(n)
        except KeyError:
            # NucleusNotFoundError subclasses KeyError; a few Database
            # subclasses still raise the plain KeyError.
            if not skip_missing:
                raise

    return result


def _optical_table(name: str) -> object:
    """Return a loaded optical table, or say how to load it."""
    table = getattr(optical.db, name, None)
    if table is None:
        from riplpy.exceptions import RiplFileNotFoundError
        raise RiplFileNotFoundError(
            f"The optical {name} are not loaded. Call riplpy.optical.load() first. If you did, "
            "their file is missing from this RIPL installation.")
    return table


def get_omp(iref: int) -> object:
    """Get an optical model potential by its reference number.

    Args:
        iref: Library number of the potential, as listed by list_omps()

    Returns:
        SphericalOMP or CoupledChannelOMP object

    Examples:
        >>> pot = riplpy.get_omp(2405)
        >>> print(pot.projectile)
        n
        >>> print(pot.header.author)
        A.J.Koning, J.P.Delaroche

    Raises:
        KeyError: If the potential is not found

    Note:
        The optical database must be loaded first via riplpy.load()
    """
    return _optical_table('potentials').get(iref)


def list_omps(projectile: str = None) -> list:
    """List all optical model potential reference numbers.

    Args:
        projectile: Optional projectile filter: 'n', 'p', 'd', 't', 'He3' (or
                    '3He', 'h', 'helion'), 'a' (or 'alpha', '4He').
                    If None, returns all potentials.

    Returns:
        List of iref values (integers)

    Examples:
        >>> all_irefs = riplpy.list_omps()
        >>> neutron_irefs = riplpy.list_omps(projectile='n')

    Note:
        The optical database must be loaded first via riplpy.load()
    """
    db = _optical_table('potentials')
    if projectile is not None:
        db = db.filter_by_projectile(projectile)
    return list(db.data.keys())


def find_omp(projectile: str, Z: int, A: int, E: float = None) -> list:
    """Find optical model potentials suitable for a specific reaction.

    Args:
        projectile: Projectile type: 'n', 'p', 'd', 't', 'He3' (or '3He', 'h',
                    'helion'), 'a' (or 'alpha', '4He')
        Z: Target atomic number or element symbol
        A: Target mass number
        E: Optional projectile energy in MeV. If provided, filters to
           potentials valid at this energy.

    Returns:
        List of matching OMP objects in database source order. The match uses
        the Z, A and E ranges stated in the library. A coupled-channel potential
        can list levels for only some nuclides in its range: check
        ``pot.get_isotope(Z, A)`` before using it.

    Examples:
        >>> # Find neutron potentials for Pb-208
        >>> pots = riplpy.find_omp('n', 82, 208)
        >>> print(len(pots))
        18

        >>> # Find potentials valid at 14 MeV
        >>> pots = riplpy.find_omp('n', 82, 208, E=14.0)

    Note:
        The optical database must be loaded first via riplpy.load()
    """
    n = _resolve_nucleus(Z, A)
    return _optical_table('potentials').find_for_reaction(projectile, n.Z, n.A, E)


def get_deformation(Z: int, A: int, Ex: float = 0.0, L: int = 2) -> object:
    """Get the first listed deformation parameter of a level.

    The source file often reports several values for one level. This function
    returns the first row in the file, which is not a recommendation. Use
    get_deformations() to compare every reported value and its source.

    Args:
        Z: Atomic number or element symbol
        A: Mass number
        Ex: Excitation energy in MeV. The nearest level within 10 keV is used.
            Most rows belong to excited levels, so the default of 0.0 rarely
            matches. The error message lists the levels of the nuclide.
        L: Deformation order (2 for quadrupole, 3 for octupole). Default: 2

    Returns:
        DeformationEntry object with beta value and metadata

    Examples:
        >>> # Get quadrupole deformation for Pu-239
        >>> deform = riplpy.get_deformation(94, 239)
        >>> print(deform.beta)
        0.369903

        >>> # Get excited state deformation for U-238
        >>> deform = riplpy.get_deformation(92, 238, Ex=0.045)

    Raises:
        KeyError: If the deformation is not found

    Note:
        The optical database must be loaded first via riplpy.load().
        The database contains excited-level deformations derived from
        experiments.
    """
    n = _resolve_nucleus(Z, A)
    return _optical_table('deformations').get(n.Z, n.A, Ex, L)


def get_deformations(Z: int, A: int, Ex: float = None, L: int = None) -> list:
    """Get every reported deformation parameter of a nucleus, one per source.

    Args:
        Z: Atomic number or element symbol
        A: Mass number
        Ex: Excitation energy in MeV. Rows within 10 keV are returned. None
            (the default) returns all levels.
        L: Deformation order (2 for quadrupole, 3 for octupole). None (the
            default) returns both.

    Returns:
        List of DeformationEntry objects in file order, empty when there is no
        matching row

    Examples:
        >>> for d in riplpy.get_deformations(6, 12, Ex=9.641, L=3):
        ...     print(d.beta, d.reference)
        0.4 JENDL-3.2
        0.831482 Kibedi

    Note:
        The optical database must be loaded first via riplpy.load().
    """
    n = _resolve_nucleus(Z, A)
    return _optical_table('deformations').get_all(n.Z, n.A, Ex, L)


def get_omp_reference(ref_num: int) -> object:
    """Get bibliographic reference for an optical model potential.

    Args:
        ref_num: Number in the list of references. It is not the number of the
            potential (iref), whose reference is in ``get_omp(iref).header``.

    Returns:
        Reference object with citation text

    Examples:
        >>> ref = riplpy.get_omp_reference(99)
        >>> print(ref.citation)
        A.J.Koning, J.P.Delaroche, Nucl. Phys. A713, 231 (2003) [Global potential].
        >>> print(ref.year)
        2003

    Raises:
        KeyError: If the reference is not found

    Note:
        The optical database must be loaded first via riplpy.load()
    """
    return _optical_table('references').get(ref_num)
