# -*- coding: utf-8 -*-
"""A configuration file for RIPL database access.

This file provides a centralized location for managing file paths and other
configuration settings for the RIPLpy library.

Path Resolution Priority:
    1. Programmatically set via set_path()
    2. Environment variable RIPL_LOCATION
    3. Config file ~/.riplpyrc
    4. Auto-detected common locations

Attributes:
    RIPL_PATH (str): The absolute path to the RIPL database on the local
        filesystem. Use get_path() to retrieve and set_path() to modify.
"""

# OS
import functools
import os
import sys
import warnings

from riplpy.exceptions import MissingDataWarning, RiplFileNotFoundError

# ========================
# Path Management
# ========================

# Internal storage for the RIPL path (set programmatically)
_ripl_path_override = None
_ripl_version_override = None

# Common locations to check for RIPL database
_COMMON_RIPL_LOCATIONS = [
    '/usr/local/share/RIPL',
    '/usr/share/RIPL',
    '/opt/RIPL',
    os.path.expanduser('~/RIPL'),
    os.path.expanduser('~/ripl'),
    os.path.expanduser('~/Data/RIPL'),
    os.path.expanduser('~/data/RIPL'),
]

# Config file location
_CONFIG_FILE = os.path.expanduser('~/.riplpyrc')


def _read_config_file() -> str | None:
    """Read RIPL path from config file if it exists."""
    if os.path.exists(_CONFIG_FILE):
        try:
            with open(_CONFIG_FILE, 'r', encoding='utf-8', errors='replace') as f:
                for line in f:
                    line = line.strip()
                    # Skip comments and empty lines
                    if not line or line.startswith('#'):
                        continue
                    # Look for RIPL_PATH = /path/to/ripl or just /path/to/ripl
                    if '=' in line:
                        key, value = line.split('=', 1)
                        if key.strip().upper() == 'RIPL_PATH':
                            path = os.path.expanduser(value.strip().strip('"').strip("'"))
                            if os.path.isdir(path):
                                return path
                    elif os.path.isdir(os.path.expanduser(line)):
                        return os.path.expanduser(line)
        except (IOError, OSError):
            pass
    return None


def _auto_detect_ripl_path() -> str | None:
    """Try to auto-detect RIPL installation in common locations."""
    for location in _COMMON_RIPL_LOCATIONS:
        if os.path.isdir(location):
            # Verify it looks like a RIPL directory (has expected subdirs)
            expected_subdirs = ['masses', 'levels', 'densities']
            if all(os.path.isdir(os.path.join(location, subdir)) for subdir in expected_subdirs):
                return location
    return None


def _resolve_ripl_path() -> str:
    """Resolve RIPL path from available sources in priority order.

    Priority:
        1. Programmatically set via set_path()
        2. Environment variable RIPL_LOCATION
        3. Config file ~/.riplpyrc
        4. Auto-detected common locations
    """
    # 1. Check programmatic override
    if _ripl_path_override is not None:
        return _ripl_path_override

    # 2. Check environment variable
    env_path = os.path.expanduser(os.environ.get('RIPL_LOCATION', ''))
    if env_path and os.path.isdir(env_path):
        return env_path

    # 3. Check config file, then 4. try auto-detection
    path = _read_config_file() or _auto_detect_ripl_path() or ''
    if env_path and path:
        warnings.warn(f"RIPL_LOCATION is not a directory: {env_path}. Using {path} instead.",
                      UserWarning, stacklevel=3)
    return path


def _normalize_version(version: str | int | None) -> str | None:
    """Normalize an explicit RIPL major version, or return None for auto."""
    if version is None:
        return None
    value = str(version).strip().lower().replace('-', '').replace('_', '')
    if value in ('', 'auto', 'detect'):
        return None
    if value in ('3', 'ripl3', '3.0', 'ripl30'):
        return 'ripl3'
    if value in ('4', 'ripl4', '4.0', 'ripl40'):
        return 'ripl4'
    raise ValueError("version must be 'auto', 'ripl3', or 'ripl4'")


def detect_versions(path: str) -> tuple[str, ...]:
    """Return the releases whose markers are present in a data tree."""
    if not path or not os.path.isdir(path):
        return ()
    ripl4_markers = (
        os.path.join('masses', 'mass-ame20.dat'),
        os.path.join('resonances', 'resonances_L0.dat'),
        os.path.join('fission', 'empirical-barriers-ripl4.dat'),
        os.path.join('gamma', 'gdr_parameters_recommended_exp_slo.dat'),
        os.path.join('gamma', 'gdr_parameters_exp_new',
                     'gdr_parameters_recommended_exp_slo.dat'),
    )
    ripl3_markers = (
        os.path.join('resonances', 'resonances0.dat'),
        os.path.join('masses', 'mass-frdm95.dat'),
        os.path.join('masses', 'mass-hfb14.dat'),
        os.path.join('densities', 'level-densities-bfmeff.dat'),
        os.path.join('gamma', 'gdr-parameters-exp.dat'),
        os.path.join('gamma', 'gdr-parameters-exp-SLO.dat'),
        os.path.join('gamma', 'gdr-parameters-exp-MLO.dat'),
        os.path.join('gamma', 'gdr-parameters&errors-exp-SLO.dat'),
        os.path.join('gamma', 'gdr-parameters&errors-exp-MLO.dat'),
    )
    return tuple(
        version for version, markers in (('ripl4', ripl4_markers), ('ripl3', ripl3_markers))
        if any(os.path.isfile(os.path.join(path, marker)) for marker in markers)
    )


def detect_version(path: str) -> str | None:
    """Identify a data tree, preferring RIPL-4 for legacy mixed-tree callers."""
    return next(iter(detect_versions(path)), None)


def check_version(path: str, version: str | int | None) -> None:
    """Raise ValueError when a tree holds only files of another release."""
    version = _normalize_version(version)
    detected = detect_versions(path)
    if version is not None and detected and version not in detected:
        raise ValueError(
            f"{path} holds {detected[0].replace('ripl', 'RIPL-')} files, not "
            f"{version.replace('ripl', 'RIPL-')}. Omit the version to detect it.")


def get_version(directory: str = None) -> str | None:
    """Return the explicitly selected or detected RIPL major version.

    An explicit selection decides for trees without marker files and for trees
    that hold both releases. It does not apply to a tree that contradicts it.
    """
    root = directory if directory is not None else _resolve_ripl_path()
    detected = detect_versions(root)
    if _ripl_version_override is not None and (not detected or _ripl_version_override in detected):
        return _ripl_version_override
    return next(iter(detected), None)


def set_version(version: str | int | None = 'auto') -> None:
    """Select ``ripl3``/``ripl4`` explicitly, or reset to automatic detection."""
    global _ripl_version_override
    _ripl_version_override = _normalize_version(version)


def set_path(path: str, version: str | int | None = 'auto') -> None:
    """Set the RIPL database path programmatically.

    This takes highest priority over environment variables and config files.

    Args:
        path: Path to the RIPL database directory.
        version: ``'auto'`` (default), ``'ripl3'``, or ``'ripl4'``. Automatic
            detection uses marker files; explicit selection is useful for
            partial trees that do not contain a version marker.

    Raises:
        ValueError: If the path does not exist or is not a directory, or if it
            holds only files of a release other than ``version``

    Examples:
        >>> import riplpy
        >>> riplpy.config.set_path('/path/to/RIPL-4')
        >>> riplpy.load()
    """
    global _ripl_path_override, RIPL_PATH

    if not os.path.isdir(path):
        raise ValueError(f"Path does not exist or is not a directory: {path}")

    check_version(path, version)

    _ripl_path_override = os.path.abspath(path)
    RIPL_PATH = _ripl_path_override
    set_version(version)


def get_path() -> str:
    """Get the current RIPL database path.

    Returns:
        The resolved RIPL path, or empty string if not configured

    Examples:
        >>> import riplpy
        >>> print(riplpy.config.get_path())
        '/usr/local/share/RIPL-4'
    """
    return _resolve_ripl_path()


def resolve_directory(directory: str = None) -> str:
    """Resolve a section loader's ``directory`` argument.

    An existing ``directory`` is returned unchanged. When it is None, the
    configured RIPL path is used (set_path(), RIPL_LOCATION env var,
    ~/.riplpyrc, or an auto-detected location). This gives every section
    ``load()`` the same fallback behavior as ``riplpy.load()``.

    Args:
        directory: Explicit path, or None to use the configured path.

    Returns:
        The resolved RIPL database directory.

    Raises:
        RiplFileNotFoundError: If the given directory does not exist. Tables
            missing from an existing directory are tolerated by the loaders.
        ValueError: If no directory is given and no path is configured.
    """
    if directory is not None:
        if not os.path.isdir(directory):
            raise RiplFileNotFoundError(f"RIPL directory does not exist: {directory}")
        return directory
    resolved = _resolve_ripl_path()
    if not resolved:
        raise ValueError(
            "No RIPL directory specified and no path configured. "
            "Either pass a directory to load(), or configure the path first:\n"
            "  - riplpy.set_path('/path/to/RIPL')\n"
            "  - Set RIPL_LOCATION environment variable\n"
            "  - Create ~/.riplpyrc config file"
        )
    return resolved


def clear_path() -> None:
    """Clear the programmatically set path, reverting to other sources."""
    global _ripl_path_override, _ripl_version_override, RIPL_PATH
    _ripl_path_override = None
    _ripl_version_override = None
    RIPL_PATH = _resolve_ripl_path()


def write_config_file(path: str) -> None:
    """Write the RIPL path to the config file for persistence.

    Args:
        path: Path to write to the config file

    Examples:
        >>> import riplpy
        >>> riplpy.config.write_config_file('/path/to/RIPL-4')
        # Creates ~/.riplpyrc with the path
    """
    path = os.path.abspath(path)
    if not os.path.isdir(path):
        raise ValueError(f"Path does not exist or is not a directory: {path}")

    from riplpy.db import open_output

    with open_output(_CONFIG_FILE, checksum=False) as f:
        f.write("# RIPLpy configuration file\n")
        f.write("# Generated automatically\n")
        f.write(f"RIPL_PATH = {path}\n")


# Initialize RIPL_PATH
# ========================
# Resolve the path on module load
RIPL_PATH = _resolve_ripl_path()

# Standardized Relative Paths for ASCII Files

# This section provides a centralized mapping of descriptive names to the
# relative paths of the ASCII data files within the RIPL database. This
# helps to avoid hardcoding paths throughout the codebase.

DATA_FILES = {

    None: "", # Default key for no file path

    # Densities section
    # =================

    # Level densities
    'densities': os.path.join('densities', 'data', 'densities.dat'),
    'densities_shellcor_ms': os.path.join('densities', 'shellcor-ms.dat'),
    'densities_shellcor_mk': os.path.join('densities', 'shellmengoninakajima.dat'),
    # Note: BSFG (level-densities-bfmeff.dat) and CT (level-densities-ctmeff.dat)
    # are not present in the public RIPL-4 github release. The keys are retained
    # so users with the older full release can still load these databases.
    'densities_bsfg': os.path.join('densities', 'level-densities-bfmeff.dat'),
    'densities_ct': os.path.join('densities', 'level-densities-ctmeff.dat'),
    'densities_egsm': os.path.join('densities', 'total', 'level-densities-egsm.dat'),
    'densities_egsm_norm': os.path.join('densities', 'total', 'level-densities-egsm-norm.dat'),

    # Microscopic combinatorial level density tables (per-Z .tab files)
    # under densities/total/<model>/zXXX.tab
    'densities_bsk14_comb_dir': os.path.join('densities', 'total', 'bsk14-comb'),
    'densities_bskg3_comb_dir': os.path.join('densities', 'total', 'bskg3-comb'),
    'densities_qrpabe_dir': os.path.join('densities', 'total', 'qrpabe'),
    'densities_thfb_comb_dir': os.path.join('densities', 'total', 'thfb-comb'),

    # Fission section
    # ===============

    # Fission Barriers
    'fission_barriers_empirical': os.path.join('fission', 'empirical-barriers-ripl4.dat'),
    'fission_barriers_empirical_new': os.path.join('fission', 'empirical-barriers-ripl4.dat'),
    'fission_barriers_empire': os.path.join('fission', 'empirical-barriers-new-EMPIRE.dat'),
    'fission_barriers_hfb': os.path.join('fission', 'empirical-hfb-barriers.dat'),
    'fission_barriers_bskg3': os.path.join('fission', 'barriers-bskg3.dat'),
    'fission_barriers_d1m': os.path.join('fission', 'barriers-d1m_lep.dat'),

    # Fission paths (per-isotope directories)
    'fission_path_bskg3_dir': os.path.join('fission', 'hfbpath-bskg3'),
    'fission_path_d1m_dir': os.path.join('fission', 'hfbpath-d1m'),

    # RMF fission paths (per-nucleus files in axial/triaxial directories)
    'fission_rmf_axial_dir': os.path.join('fission', 'RMF', 'Path_Axial'),
    'fission_rmf_triaxial_dir': os.path.join('fission', 'RMF', 'Path_Triaxial'),

    # Fission saddle-point level densities (per-Z files in subdirs Max1/Max2/Max3/Min1/Min2)
    'fission_nld_bskg3_dir': os.path.join('fission', 'nld-fis-bskg3'),

    # Gamma section
    # =============
    #
    # The RIPL-4 github release reorganizes the gamma layout substantially.
    # Legacy single-file products (e.g. ``gamma/gamma-strength-micro``,
    # ``gamma/gdr-parameters-theor.dat``, and ``gamma/data/...``) are no longer
    # shipped. The keys below point at the new locations; absent legacy keys are
    # retained for backwards compatibility but the corresponding loaders are
    # tolerant to the underlying file being missing.

    # Gamma-ray strength functions (legacy single-file product; not in github)
    'gsf_data': os.path.join('gamma', 'data', 'gsf', 'gsf_Z{Z:03d}A{A:03d}.dat'),

    # Theoretical / experimental GDR parameter compilations
    'gdr_parameters_theor': os.path.join('gamma', 'gdr-parameters-theor.dat'),
    'gdr_parameters_exp': os.path.join('gamma', 'data', 'ripl3-gdr-parameters&errors-exp-SLO.dat'),

    # RIPL-4 recommended experimental SLO / SMLO GDR parameters
    'gdr_parameters_recommended_exp_slo': os.path.join(
        'gamma', 'gdr_parameters_exp_new', 'gdr_parameters_recommended_exp_slo.dat'
    ),
    'gdr_parameters_recommended_exp_smlo': os.path.join(
        'gamma', 'gdr_parameters_exp_new', 'gdr_parameters_recommended_exp_smlo.dat'
    ),
    # Experimental values WITH errors (two-line records)
    'gdr_parameters_errors_exp_slo': os.path.join(
        'gamma', 'gdr_parameters_exp_new', 'gdr_parameters&errors_exp_slo.dat'
    ),
    'gdr_parameters_errors_exp_smlo': os.path.join(
        'gamma', 'gdr_parameters_exp_new', 'gdr_parameters&errors_exp_smlo.dat'
    ),
    # Broader SLO / SMLO fits including systematics (~8980 entries)
    'gdr_parameters_systematics_slo': os.path.join(
        'gamma', 'gdr_parameters_exp&systematics', 'gdr-parameters_exp&systematics_slo.dat'
    ),
    'gdr_parameters_systematics_smlo': os.path.join(
        'gamma', 'gdr_parameters_exp&systematics', 'gdr-parameters_exp&systematics_smlo.dat'
    ),

    # D1M+QRPA per-nucleus gamma strength predictions
    'gsf_d1m_dir': os.path.join('gamma', 'd1m'),

    # SMLO E1 photoabsorption tables (per-nucleus, fe1_the_<Z>_<A>_photoabs_h_SMLO.dat)
    'gsf_smlo_e1_dir': os.path.join('gamma', 'smlo_E1'),
    # SMLO M1 strength tables (per-Z files, e.g. z026_m1)
    'gsf_smlo_m1_dir': os.path.join('gamma', 'smlo_M1'),
    # TLO data (per-Z FE1_zXXX.dat files)
    'gsf_tlo_dir': os.path.join('gamma', 'tlo'),

    # Photon Strength Function Database (PSFDatabase-v2024.1, multi-format)
    'psf_database_dir': os.path.join('gamma', 'PSFDatabase-v2024.1'),

    # Levels section
    # ==============

    # Levels
    'levels_param': os.path.join('levels', 'levels-param.data'),
    'discrete_levels': os.path.join('levels', 'z{Z:03d}.dat'),

    # Masses section
    # ==============

    # Mass models
    'mass_ame20': os.path.join('masses', 'mass-ame20.dat'),
    'mass_bskg3': os.path.join('masses', 'mass-bskg3.dat'),
    'mass_d1m': os.path.join('masses', 'mass-d1m.dat'),
    'mass_frdm12': os.path.join('masses', 'mass-frdm12.dat'),
    'mass_frdm95': os.path.join('masses', 'mass-frdm95.dat'),
    'mass_hfb14': os.path.join('masses', 'mass-hfb14.dat'),
    'mass_hfb27': os.path.join('masses', 'mass-hfb27.dat'),
    'mass_ws4': os.path.join('masses', 'mass-ws4.dat'),

    # Deformations
    'deformations_gs_exp': os.path.join('masses', 'gs-deformations-exp.dat'),

    # Abundances
    'abundances': os.path.join('masses', 'abundance.dat'),

    # Optical Model section
    # =====================

    # Optical Model Parameters
    'om_deformations': os.path.join('optical', 'om-data', 'om-deformations.dat'),
    # RIPL-4 ships two versions of these three files; see OPTICAL_FILE_SETS.
    'om_parameter_u': os.path.join('optical', 'om-summary-2026', 'om-parameter-u.dat'),
    'om_index': os.path.join('optical', 'om-summary-2026', 'omp-index.txt'),
    'om_index_by_z': os.path.join('optical', 'om-data', 'om-index-by-Z.txt'),
    'om_references': os.path.join('optical', 'om-summary-2026', 'references'),
    'om_mod_potentials_dir': os.path.join('optical', 'om-data', 'mod-potentials'),
    'om_rop2013': os.path.join('optical', 'om-data', 'ROP2013za.dat'),
    'om_atomki_dir': os.path.join('optical', 'atomki'),

    # Resonances section
    # ==================

    # Resonances
    'resonances_swave': os.path.join('resonances', 'resonances_L0.dat'),
    'resonances_pwave': os.path.join('resonances', 'resonances_L1.dat'),
}

# Canonical filenames by RIPL generation. ``DATA_FILES`` remains the RIPL-4
# default for source compatibility; this table contains the path differences
# needed for legacy trees. Candidate selection is centralized here so section
# modules do not each implement their own version checks.
RIPL3_DATA_FILES = {
    'densities_egsm': os.path.join('densities', 'level-densities-egsm.dat'),
    'densities_egsm_norm': os.path.join('densities', 'level-densities-egsm-norm.dat'),
    'fission_barriers_empirical': os.path.join('fission', 'empirical-barriers.dat'),
    'fission_barriers_empirical_new': os.path.join('fission', 'empirical-barriers-new.dat'),
    'gdr_parameters_exp': os.path.join('gamma', 'gdr-parameters-exp.dat'),
    'gdr_parameters_exp_mlo': os.path.join('gamma', 'gdr-parameters&errors-exp-MLO.dat'),
    'gdr_parameters_recommended_exp_slo': os.path.join(
        'gamma', 'gdr-parameters&errors-exp-SLO.dat'),
    'gdr_parameters_recommended_exp_smlo': os.path.join(
        'gamma', 'gdr-parameters&errors-exp-MLO.dat'),
    'gdr_parameters_errors_exp_slo': os.path.join(
        'gamma', 'gdr-parameters&errors-exp-SLO.dat'),
    'gdr_parameters_errors_exp_smlo': os.path.join(
        'gamma', 'gdr-parameters&errors-exp-MLO.dat'),
    # Earlier working copies omitted ``&errors`` from these filenames.
    'gdr_parameters_recommended_exp_slo_plain': os.path.join(
        'gamma', 'gdr-parameters-exp-SLO.dat'),
    'gdr_parameters_recommended_exp_smlo_plain': os.path.join(
        'gamma', 'gdr-parameters-exp-MLO.dat'),
    # RIPL-3 stores all isotopes for an element in one zNNN file; the RIPL-4
    # compatibility path above is one file per nucleus.
    'gsf_data': os.path.join('gamma', 'gamma-strength-micro', 'z{Z:03d}.dat'),
    'resonances_swave': os.path.join('resonances', 'resonances0.dat'),
    'resonances_pwave': os.path.join('resonances', 'resonances1.dat'),
    # The RIPL-3 optical segment stores these files directly in optical/;
    # RIPL-4 reorganizes them under optical/om-data/ and renames the indexes.
    'om_deformations': os.path.join('optical', 'om-deformations.dat'),
    'om_parameter_u': os.path.join('optical', 'om-parameter-u.dat'),
    'om_index': os.path.join('optical', 'omp-index-RIPL-ID.txt'),
    'om_index_by_z': os.path.join('optical', 'omp-index-ordered-by-Z.txt'),
    'om_references': os.path.join('optical', 'references-RIPL-ID.txt'),
}

# Files of the optical potential library that were published together, in order
# of preference. An index identifies papers by their number in its own reference
# list, so the two are never taken from different sets. The om-data potentials
# are older: they lack 2417, 5417 and 5420 and differ in seven others.
OPTICAL_FILE_SETS = {
    'ripl4': (
        {key: DATA_FILES[key] for key in ('om_index', 'om_references', 'om_parameter_u')},
        {'om_index': os.path.join('optical', 'om-data', 'om-index.txt'),
         'om_references': os.path.join('optical', 'om-data', 'om-references.txt'),
         'om_parameter_u': os.path.join('optical', 'om-data', 'om-parameter-u.dat')},
    ),
    'ripl3': (
        {key: RIPL3_DATA_FILES[key] for key in ('om_index', 'om_references', 'om_parameter_u')},
    ),
}


def select_optical_files(root: str, releases: tuple) -> dict:
    """Choose the index, reference list and parameter file of one published set.

    A set with both an index and a reference list is preferred. A file missing
    from the chosen set is not replaced from another one, so a lookup can fail
    but cannot return another paper. The parameter file is the exception: each
    potential in it carries its own citation.

    Args:
        root: RIPL database directory.
        releases: Keys of OPTICAL_FILE_SETS in order of preference.

    Returns:
        Path relative to ``root`` for each key, whether or not the file exists.
    """
    sets = [files for release in releases for files in OPTICAL_FILE_SETS[release]]
    present = [{key for key, path in files.items() if os.path.isfile(os.path.join(root, path))}
               for files in sets]
    chosen = max(range(len(sets)), key=lambda i: (
        {'om_index', 'om_references'} <= present[i], 'om_index' in present[i], len(present[i]), -i))
    result = dict(sets[chosen])
    if 'om_parameter_u' not in present[chosen]:
        result['om_parameter_u'] = next(
            (files['om_parameter_u'] for files, found in zip(sets, present) if 'om_parameter_u' in found),
            result['om_parameter_u'])
    return result


# Directories that moved between the legacy and current trees. The values are
# relative to the RIPL root and are checked in version-preference order.
RIPL3_DATA_DIRS = {
    'densities_hfb': (
        os.path.join('densities', 'level-densities-hfb'),
        os.path.join('densities', 'total', 'level-densities-hfb'),
    ),
    'gamma_gsf': (os.path.join('gamma', 'gamma-strength-micro'),),
    'fission_hfb_paths': (os.path.join('fission', 'HFB2007'),),
    'fission_saddle_densities': (os.path.join('fission', 'leveldensities'),),
    'om_mod_potentials_dir': (os.path.join('optical', 'mod-potentials'),),
    'om_atomki_dir': (os.path.join('optical', 'atomki'),),
}

# Tables that a release does not contain. load() leaves them empty when the user
# chose that release, even if the folder holds the files of the other one.
ABSENT_TABLES = {
    'ripl3': {
        'densities': {'bsk14_comb', 'bskg3_comb', 'qrpabe', 'thfb_comb'},
        'fission': {'bskg3_barriers', 'd1m_barriers', 'empire_barriers', 'hfbpath_bskg3',
                    'hfbpath_d1m', 'rmf_axial', 'rmf_triaxial'},
        'gamma': {'experiment_systematics_slo', 'experiment_systematics_smlo', 'gsf_d1m',
                  'smlo_e1', 'smlo_m1'},
        'masses': {'ame20', 'bskg3', 'd1m', 'deformations', 'density_bskg3', 'density_d1m',
                   'frdm2012', 'hfb27', 'ws4'},
        'optical': {'rop2013'},
    },
    'ripl4': {
        'densities': {'bsfg', 'ct', 'hfb', 'shellcorr_mk'},
        'fission': {'hfb_barriers', 'hfbpath_hfb2007'},
        'gamma': {'legacy_experimental_gdr', 'theory_gdr'},
        'masses': {'frdm1995', 'hfb14'},
    },
}


def in_chosen_release(table: str, directory: str = None) -> bool:
    """Return whether to load a table such as ``'masses.ame20'``.

    False only if the user chose a release that does not contain it.
    """
    section, _, name = table.partition('.')
    return not (release_is_explicit(directory)
                and name in ABSENT_TABLES[get_version(directory)].get(section, ()))


def missing_in_section(module, directory: str = None) -> list:
    """List the databases of a section module that hold no entries.

    Leaves out the tables that the section skips unless asked and those that
    the selected release never had.
    """
    accessor = getattr(module, 'db', None)
    if not callable(accessor):
        return []
    section = module.__name__.rpartition('.')[2]
    ignored = set(getattr(module, '_deferred', ()))
    if get_version(directory) == 'ripl3':
        ignored |= ABSENT_TABLES['ripl3'].get(section, set())
    missing = set(accessor._absent)
    for name in accessor():
        # Truth rather than length: counting could read a whole table.
        if not getattr(accessor, name):
            missing.add(name)
    return sorted(missing - ignored)


def warn_not_loaded(name: str, exc: Exception) -> None:
    """Warn that a section or table could not be read. Logging alone is not visible."""
    warnings.warn(f"riplpy.{name} is not completely loaded: {exc}",
                  MissingDataWarning, stacklevel=3)


def warns_if_missing(load):
    """Make the ``load()`` of a section warn about the databases it left empty.

    riplpy.load() calls the undecorated function and warns once for all sections.
    """
    @functools.wraps(load)
    def wrapper(directory: str = None, *args, **kwargs):
        load(directory, *args, **kwargs)
        missing = missing_in_section(sys.modules[load.__module__], directory)
        if missing:
            section = load.__module__.rpartition('.')[2]
            warnings.warn(
                f"{load.__module__}.load(): {len(missing)} database(s) are empty because their data "
                f"files were not found (or held no entries) under {resolve_directory(directory)}: "
                f"{', '.join(f'{section}.{name}' for name in missing)}. "
                "Lookups in these databases will fail.",
                MissingDataWarning, stacklevel=2)
    return wrapper

RIPL4_DATA_DIRS = {
    'densities_bsk14_comb': (os.path.join('densities', 'total', 'bsk14-comb'),),
    'densities_bskg3_comb': (os.path.join('densities', 'total', 'bskg3-comb'),),
    'densities_qrpabe': (os.path.join('densities', 'total', 'qrpabe'),),
    'densities_thfb_comb': (os.path.join('densities', 'total', 'thfb-comb'),),
    'gamma_gsf_d1m': (os.path.join('gamma', 'd1m'),),
    'gamma_smlo_e1': (os.path.join('gamma', 'smlo_E1'),),
    'gamma_smlo_m1': (os.path.join('gamma', 'smlo_M1'),),
    'gamma_tlo': (os.path.join('gamma', 'tlo'),),
    'gamma_psf': (os.path.join('gamma', 'PSFDatabase-v2024.1'),),
    'fission_hfbpath_bskg3': (os.path.join('fission', 'hfbpath-bskg3'),),
    'fission_hfbpath_d1m': (os.path.join('fission', 'hfbpath-d1m'),),
    'fission_nld': (os.path.join('fission', 'nld-fis-bskg3'),),
    'om_mod_potentials_dir': (os.path.join('optical', 'om-data', 'mod-potentials'),),
    'om_atomki_dir': (os.path.join('optical', 'atomki'),),
}


def release_is_explicit(directory: str = None) -> bool:
    """Return whether the release of a tree was chosen by the user and not detected.

    A tree can hold files of both releases. Files of the other release replace
    absent ones only if the user did not choose a release.
    """
    return _ripl_version_override is not None and get_version(directory) == _ripl_version_override


def resolve_data_file_path(key: str, directory: str = None, **kwargs) -> str:
    """Resolve a data-file key against a selected or detected RIPL layout.

    Existing files are preferred. A file of the other release is used only if
    the release was detected and not chosen. When a data file is absent, the path
    for the selected version is returned so the exception names the expected file. ``directory`` always takes precedence over the configured root.
    """
    if key not in DATA_FILES:
        raise KeyError(f"Data file key '{key}' not found in configuration.")

    root = directory
    if root is None:
        root = _resolve_ripl_path()
    version = get_version(root)
    explicit = release_is_explicit(root)
    if root and key in OPTICAL_FILE_SETS['ripl4'][0]:
        releases = ('ripl3', 'ripl4') if version == 'ripl3' else ('ripl4', 'ripl3')
        releases = releases[:1] if explicit else releases
        return os.path.join(root, select_optical_files(root, releases)[key])
    candidates = []
    if version == 'ripl3' and key in RIPL3_DATA_FILES:
        candidates.append(RIPL3_DATA_FILES[key])
    candidates.append(DATA_FILES[key])
    if key in RIPL3_DATA_FILES and RIPL3_DATA_FILES[key] not in candidates:
        candidates.append(RIPL3_DATA_FILES[key])
    if explicit:
        candidates = candidates[:1]
    candidates = [p.format(**kwargs) if '{' in p else p for p in candidates]

    if root:
        for relative_path in candidates:
            full_path = os.path.join(root, relative_path)
            if os.path.isfile(full_path):
                return full_path
        return os.path.join(root, candidates[0])
    return candidates[0]


def resolve_data_dir(key: str, directory: str = None) -> str:
    """Resolve a version-specific data directory, returning the preferred path.

    This helper returns a deterministic path even when the directory is
    absent; callers can then report missing data in the same way as file
    loaders.
    """
    root = directory
    if root is None:
        root = _resolve_ripl_path()
    version = get_version(root)
    ripl3_paths = RIPL3_DATA_DIRS.get(key, ())
    ripl4_paths = RIPL4_DATA_DIRS.get(key, ())
    candidates = list(ripl3_paths + ripl4_paths if version == 'ripl3'
                      else ripl4_paths + ripl3_paths)
    if release_is_explicit(root):
        candidates = list(ripl3_paths if version == 'ripl3' else ripl4_paths) or candidates
    if not candidates:
        raise KeyError(f"Data directory key '{key}' not found in configuration.")
    if root:
        for relative_path in candidates:
            full_path = os.path.join(root, relative_path)
            if os.path.isdir(full_path):
                return full_path
        return os.path.join(root, candidates[0])
    return candidates[0]

def get_data_file_path(key: str, directory: str = None, **kwargs) -> str:
    """Constructs the full path to a data file.

    Arguments:
        key (str): The key corresponding to the data file in the DATA_FILES dict.
        **kwargs: Formatting arguments for paths that require them (e.g., Z and A).

    Returns:
        str: The absolute path to the data file.
    """
    return resolve_data_file_path(key, directory=directory, **kwargs)

