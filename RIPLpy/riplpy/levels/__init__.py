
# RIPLpy
from riplpy.config import resolve_directory as _resolve_directory
from riplpy.config import warns_if_missing as _warns_if_missing
from riplpy.db import _DbAccessor
from riplpy.exceptions import RiplFileNotFoundError as _RiplFileNotFoundError

# Local
from .core import *
from . import ct as ct
from . import discrete as discrete

# ========================

db = _DbAccessor()

# Shorthand aliases for the verbose canonical names.
db.add_alias('ct', 'constant_temperature')
db.add_alias('discrete', 'discrete_levels')

# ========================

@_warns_if_missing
def load(directory: str = None) -> None:
    """Load the entire database of the Levels section of RIPL.

       Args:
           directory: Path to the RIPL database. If None, the configured path
               is used (set_path(), RIPL_LOCATION env var, ~/.riplpyrc, or an
               auto-detected location).

       The level schemes of an element are read when they are first used.
    """
    directory = _resolve_directory(directory)

    # The entire discrete level database
    db.discrete_levels = discrete.load_all(directory)

    # The constant temperature fit database
    try:
        db.constant_temperature = ct.load(directory)
    except _RiplFileNotFoundError:
        db.constant_temperature = ct.Database()

