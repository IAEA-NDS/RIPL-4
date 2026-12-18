# RIPLpy

Query the Reference Input Parameter Library (RIPL) from Python, the command
line or an AI agent using the Model Context Protocol (MCP).

## Overview

RIPLpy provides access to the RIPL nuclear physics database, containing evaluated nuclear data for applications in nuclear reaction calculations, astrophysics simulations, and nuclear structure studies.

**Supported RIPL Sections:**
- **masses** - Atomic masses and mass models (AME2020, FRDM2012, HFB27, BSkG3, D1M, WS4)
- **densities** - Nuclear level density parameters (EGSM and microscopic combinatorial models)
- **fission** - Fission barrier heights and parameters
- **gamma** - Giant dipole resonance and gamma strength functions
- **levels** - Discrete nuclear level schemes
- **resonances** - Neutron resonance parameters (s-wave and p-wave)
- **optical** - Optical model potentials (587 parameterizations)

> **RIPL-3 legacy support.** Some databases (mass models FRDM1995 / HFB14;
> level densities BSFG / CT / HFB; Mengoni-Nakajima shell corrections;
> theoretical GDR parameters) are RIPL-3 legacy products. They ship with the
> full RIPL distribution but are **not** part of the RIPL-4 GitHub release.
> RIPLpy retains their readers/writers and skips them with a warning when the
> data files are absent, so code works against both layouts.

## Quick start

RIPLpy requires Python 3.10 or later and a separate copy of the RIPL data.
The example below uses the `dataframe` extra for pandas.

```sh
python -m pip install "riplpy[dataframe]==1.0"
git clone https://github.com/IAEA-NDS/RIPL-4
riplpy --path ./RIPL-4 query masses.ame20 --nuclide 208Pb --field Mexp
```

The RIPL-3 files are at <https://www-nds.iaea.org/RIPL-3/>. They are needed only
for the older models listed above and for comparisons between releases. In the
examples, replace `/path/to/RIPL-3` and `/path/to/RIPL-4` with your folders, or
leave out the parts that use a release you do not have.

Open each installation independently. Discovery reads the catalog and checks
for local files. Queries load the selected table or element file on demand.
Call `RiplLibrary.open()` to use the configured installation. Select
`version='ripl3'` or `version='ripl4'` explicitly if both sets of release
markers are present.

```python
from riplpy import RiplLibrary

r3 = RiplLibrary.open('/path/to/RIPL-3')
r4 = RiplLibrary.open('/path/to/RIPL-4')

ame = r4.dataset('masses.ame20')
print(ame.describe()['fields']['Mexp'])
print(ame.query('68Ge', fields=['Mexp', 'Err'])['records'])
df = ame.to_dataframe(Z=32, fields=['Mexp', 'Err'])
print(df.attrs['citations'])
page = r3.query('gamma.experiment_slo_errors', Z=6, A=12)
print(page['records'], page['source']['sha256'])

# Limit the excitation energy range and return one parity from a density table.
slice_ = r4.query('densities.bsk14_comb', Z=26, A=57,
                  energy=[0.0, 2.0], parity='positive', spin='3/2')
```

For an exact lookup, pass `nuclide="68Ge"`, `"68-Ge"`, `"germanium-68"`,
or ZA `32068`. Python accepts pairs such as `(32, 68)` and `("Ge", 68)`.
The second value in a plain pair is the mass number. To use neutron
number, pass `{"Z": 32, "N": 36}`, `{"sym": "Ge", "N": 36}`, or
`Nuclide.parse(("Ge", 36), count="N")`. Use the same selectors in
`get_records` batches and `compare_records`. The agent tools accept JSON
arrays for mass-number pairs and objects for named fields.

Use the canonical dataset IDs returned by `list_datasets()`. The dataset
description lists the required selectors, nested fields, units, and axes
where available. Energy bounds apply to the named dataset axis. Projected
arrays retain their coordinates, and an interval with no samples is reported
as an empty slice. Query results include source-relative paths, checksums,
model and release identifiers, and units.
The `next_offset` and `expected_sha256` options let you page against a
known source. The discovery states are `available`, `missing_file`, and
`not_in_release`. A failed exact lookup raises a `QueryError` with code
`record_not_found`. Missing values reported by a source reader remain null.
The catalog covers selected datasets in all seven sections. Continue to use
the section loaders for datasets outside this catalog.
For D1M and SMLO ZIP distributions, the query loads only the requested
archive member and reports the member name and checksum. Use
`gamma.d1m_e1` and `gamma.d1m_m1` to select multipolarity explicitly.

```sh
riplpy --path /path/to/RIPL-4 doctor
riplpy --path /path/to/RIPL-4 catalog --section masses
riplpy --path /path/to/RIPL-4 query masses.ame20 --z 82 --a 208 --field Mexp
riplpy --path /path/to/RIPL-4 query masses.ame20 --nuclide 68-Ge
riplpy query masses.ame20 --path /path/to/RIPL-4 --nuclide 68Ge \
  --field Mexp --field Err --format table --manifest-out ge68.json
riplpy --path /path/to/RIPL-4 query masses.ame20 --z 82 --limit 25 --jsonl
riplpy --path /path/to/RIPL-4 compare masses.ame20 masses.frdm2012 --z 82 --a 208
riplpy schema
riplpy tool-schemas
```

Each query page contains a versioned `citation` with the RIPL release,
dataset, model, source-relative filename, checksum, and native record keys.
A page has `warnings` if the reference numbers of the optical files do not match.
The checksum covers the source file or the named archive member. Repeated
fits for one nuclide have zero-based occurrence numbers in source order.
The `compare` command and `compare_records()` return two independently
cited lookups. Use the isotope-chain workflow for a quantitative comparison
of compatible mass-excess fields. JSONL results cite each record individually.

Save the `manifest` object as JSON and pass it to
`riplpy --path /path/to/RIPL replay manifest.json` or
`RiplLibrary.replay(manifest)`. It records the operation, normalized
arguments, reader version, citation, and a checksum of the returned values and
units. Replay repeats the query and stops with `source_changed` when the data
file differs or `result_changed` when the values differ. Its `verification`
field reports what was checked. The optical index and the reference list are
checked against each other, and the `warnings` of a saved page are kept if the
other file is missing or has changed. Use the recorded reader version when you need
to reproduce results with the same parser.

## Shareable isotope-chain analyses

Compare atomic mass excesses from AME2020, FRDM1995, and FRDM2012. The
comparison matches proton number, mass number, and state, retains rows with
missing inputs, and reports the subtraction direction in each residual column.
The AME2020 status distinguishes measured and recommended masses. Its
reported experimental or evaluation uncertainties are kept separately from
model differences.

```sh
pip install 'riplpy[analysis]'
riplpy compare-chain masses.frdm2012 masses.frdm1995 --path /path/to/RIPL-4 \
  --other-path /path/to/RIPL-3 --element Ge --reference masses.ame20 \
  --bundle germanium --ro-crate
riplpy bundle verify germanium --source ripl3=/path/to/RIPL-3 --source ripl4=/path/to/RIPL-4
```

```python
from riplpy.analysis import AnalysisBundle, compare_chain

result = compare_chain(r4, 'masses.frdm2012', 'masses.frdm1995', element='Ge',
                       other_library=r3, reference_dataset='masses.ame20')
result.write_bundle('germanium')
AnalysisBundle('germanium').verify({'ripl3': r3, 'ripl4': r4})
```

The directory contains CSV and Parquet tables, a residual figure, a summary,
and a manifest with the pinned query inputs, citations, and logical row
checksum. A separate index verifies the artifact files. You can view the
outputs offline. Verification repeats the analysis from the RIPL sources and
compares the manifest, CSV and Parquet tables, and summary with the result. The
figure and the optional provenance metadata are compared with their stored
checksums only. The report lists both groups as `reproduced` and
`checksum_only`.
`--ro-crate` adds interoperable provenance metadata.

## Agent integrations

For direct function calling, instantiate `riplpy.agent_tools.RiplTools(r4)`,
pass `definitions()` to a framework that accepts portable tool declarations,
and dispatch a response's tool name and decoded arguments with
`call(name, arguments)`. Choose `openai-responses`, `openai-chat-completions`,
or `anthropic` for provider-specific declarations. The same formats are
available through `riplpy tool-schemas --format FORMAT`. The shorthand
`openai` selects OpenAI Responses. The dispatcher runs locally.

```python
from riplpy.agent_tools import RiplTools

tools = RiplTools(r4, additional_libraries={'legacy': r3})
result = tools.call('ripl_compare_records', {
    'dataset': 'masses.frdm2012',
    'other_dataset': 'masses.frdm1995',
    'other_library': 'legacy',
    'Z': 82, 'A': 208,
    'fields': ['Mth'], 'other_fields': ['Mth'],
})
```

For local MCP over stdio, install `riplpy[mcp]` or use
`pip install '.[mcp]'` from a checkout. Register the server with an absolute
data path. For example:

```sh
codex mcp add riplpy -- riplpy-mcp --path /path/to/RIPL-4
claude mcp add riplpy -- riplpy-mcp --path /path/to/RIPL-4
```

Use an absolute executable path if the client cannot find `riplpy-mcp`.
Add `--library legacy=/path/to/RIPL-3` to the server command, then use
`ripl_list_libraries` and pass `library="legacy"` to query or replay there.
Discovery returns a compact dataset list by default. Use `ripl_describe_dataset`
for per-field metadata or request `detail="full"` for the full catalog.
`ripl_compare_chain` returns a cited isotope-chain result without writing files.
MCP and the direct dispatcher use the same tool definitions. The canonical names use the `ripl_` prefix, and
previous names such as `query_records` still dispatch. Use
`riplpy-mcp --legacy-tool-names` or `definitions(legacy_names=True)` if your
client discovers tools by their previous names. Inspect the versioned
contract with `riplpy tool-schemas --format contract` or the
`riplpy://tools/contract` MCP resource.

The [portable RIPL research skill](https://github.com/mrmumpow/riplpy/blob/main/riplpy/skills/ripl-research/SKILL.md) is
available as `riplpy://skills/ripl-research` over MCP. From an installed
wheel, `riplpy skill` prints it and `riplpy skill export DIRECTORY` creates
`DIRECTORY/ripl-research/SKILL.md`. Use the skills directory configured in
your agent client as the destination.
For retrieval or indexing, `riplpy schema` emits the offline catalog without
requiring a RIPL installation. Use query tools for values and citations.

### A worked example

Asked how well FRDM2012 reproduces the mass of Pb-208, an agent makes the
calls below. They take the same names and arguments over MCP. Here they go
through `tools.call()`, and each comment gives the answer from RIPL-4.

```python
# 1. Find the data sets of a section, then the fields and units of one.
tools.call('ripl_list_datasets', {'section': 'masses'})['result'][0]['dataset']
# 'masses.ame20'
tools.call('ripl_describe_dataset', {'dataset': 'masses.ame20'})['result']['fields']['Mexp']
# {'type': 'float', 'description': 'Measured or recommended atomic mass excess [MeV]', 'unit': 'MeV'}

# 2. Ask for one nuclide and only the fields that are needed.
page = tools.call('ripl_query_records', {
    'dataset': 'masses.ame20', 'nuclide': 'Pb-208', 'fields': ['Mexp', 'Err'],
})['result']
page['records']
# [{'n': {'Z': 82, 'A': 208, 'symbol': 'Pb'}, 'Mexp': -21.749, 'Err': 0.001}]
page['units']
# {'Mexp': 'MeV', 'Err': 'MeV'}

# 3. Quote the citation with the value. It names the file and its checksum.
page['citation']['source']
# {'dataset': 'masses.ame20', 'model': 'ame20', 'file': 'masses/mass-ame20.dat'}
page['citation']['checksum']['digest'][:12]
# '820828a00b67'

# 4. Keep the manifest. A replay shows later if the file or the values have changed.
tools.call('ripl_replay', {'manifest': page['manifest']})['result']['verification']
# {'source': 'verified', 'result': 'verified'}

# 5. A failed call is an answer with a stable code, not an exception.
tools.call('ripl_query_records', {'dataset': 'masses.ame20', 'nuclide': 'Pb-400'})
# {'error': {'code': 'record_not_found', 'message': 'No matching record in masses.ame20.'}}

# 6. Get the model beside the measurement. Each side has its own citation.
both = tools.call('ripl_compare_records', {
    'dataset': 'masses.ame20', 'other_dataset': 'masses.frdm2012', 'nuclide': 'Pb-208',
    'fields': ['Mexp'], 'other_fields': ['Mth'],
})['result']
both['left']['records'][0]['Mexp'], both['right']['records'][0]['Mth']
# (-21.749, -20.92)
both['right']['citation']['source']['file']
# 'masses/mass-frdm12.dat'
```

The agent can then answer that FRDM2012 gives -20.92 MeV where the measured
mass excess is -21.749 ± 0.001 MeV, and name both files with their checksums.

### Compatibility contract

Within the 1.x series, existing public library methods, CLI commands, and
tool names stay available. The query result and replay manifest use their
own `schema_version`. Future 1.x releases may add fields, tools, and datasets.
Consumers should tolerate extra fields and check `schema_version` before
replaying a manifest. RIPLpy preserves existing readers and writers through
the section APIs. A tool call returns either `result` or an `error` object
with a stable code. CLI data errors use JSON on stderr and exit with status
1. Command syntax errors use argparse diagnostics and exit with status 2.

From a checkout with the MCP extra installed, run the reference
workflows against local data to check Python, CLI, function tools, MCP,
and replay together:

```sh
python -m tools.check_agent_workflows /path/to/RIPL-3 /path/to/RIPL-4
```

## Installation

For the Python API and command line, install the base package from PyPI.
Include the `mcp` extra to run the local MCP server.

```bash
python -m pip install riplpy
python -m pip install "riplpy[mcp]"  # includes riplpy-mcp
```

For development, clone the repository and install an editable copy.
Changes to the Python source then take effect without reinstalling.

```bash
git clone https://github.com/mrmumpow/riplpy
cd riplpy
python -m pip install -e .
```

### Optional features

`pandas` and `numpy` are only required for their respective DataFrame and
array exporters (`to_dataframe()` / `to_numpy()` and their `riplpy.*`
wrappers); everything else, including the CSV/JSON/list/ASCII exporters, works
without either. Install them via extras:

```bash
pip install -e ".[dataframe]"     # pandas, for to_dataframe()
pip install -e ".[numpy]"         # numpy, for to_numpy()
pip install -e ".[dataframe,numpy]"   # both
pip install -e ".[all]"           # the two above
pip install -e ".[analysis]"      # matplotlib and pyarrow, for analysis bundles
pip install -e ".[mcp]"           # the MCP server for AI agents
```

(Drop the `-e` for a non-editable install.)

## Configuration

RIPLpy searches for the RIPL database in this order:
1. Path set via `riplpy.set_path()`
2. `RIPL_LOCATION` environment variable
3. `~/.riplpyrc`, a text file with the line `RIPL_PATH = /path/to/RIPL-4`
4. Common folders such as `~/RIPL`, if one holds RIPL data

A warning says which folder is used when `RIPL_LOCATION` is not a directory.

```python
import riplpy

# Option 1: Set path programmatically
riplpy.set_path('/path/to/RIPL-4')

# Option 2: Environment variable
import os
os.environ['RIPL_LOCATION'] = '/path/to/RIPL-4'

# Check current path
print(riplpy.get_path())
```

## Damaged files

A missing row, or a file that was cut exactly after a row, leaves a table that reads
without an error. RIPLpy therefore compares every file that it reads with the SHA-256
checksums of the published RIPL files, and gives a warning if it differs. Check a whole
installation after a download or a copy with

```bash
riplpy --path /path/to/RIPL-4 verify
```

It lists files that are `changed`, `missing`, `older` (an earlier published version),
`saved` (written by RIPLpy) or `unknown`, and returns 1 if a file is changed or missing.
`RiplLibrary.verify()` gives the same result, and the pages of `RiplLibrary` carry the
warning in `warnings`.

- These warnings, and those about rows that could not be read or files that are
  missing, are a `riplpy.exceptions.DamagedFileWarning`. To stop instead of going on
  with data that may be incomplete, add
  `warnings.simplefilter('error', riplpy.exceptions.DamagedFileWarning)`.
- `save()` writes the checksum of the table to `<name>.sha256` beside it. Keep the two
  files together. If you edit a saved table by hand, delete its checksum file.
- A file that fails the check is never overwritten. Save under another name, or move the
  file away first.
- A file that is in no list, such as your own table or the separate PSF and TLO
  files, cannot be checked. `shasum -a 256 * > SHA256SUMS` (`sha256sum` on Linux) in its
  folder adds that protection. The same holds for a copy of a RIPL file outside its
  section folder, such as `masses`.
- The list covers every version of the [RIPL-4 repository](https://github.com/IAEA-NDS/RIPL-4)
  up to the commit named in `riplpy/checksums.txt`. A newer file gives the warning until
  RIPLpy is updated; `git status` in the RIPL-4 folder tells whether it was changed.
  For RIPL-3 the list describes the copy that RIPLpy is tested with.

## Core API

The section loaders and `riplpy.load()` populate the global database accessors.
`riplpy.load()` takes a second or two. The discrete levels and the spin-dependent
level densities are stored in one file per element, and the file of an element is
read when you first use it. If you change the files, load them again.

### Working with Nuclei

```python
from riplpy import Nuclide, Nucleus, Element

# Create nuclei using different specifications
pb208 = Nuclide(Z=82, A=208)       # By Z and A
sn132 = Nuclide(Z=50, N=82)        # By Z and N
fe56  = Nuclide(sym='Fe', A=56)    # By symbol and A

# Access properties
print(pb208.Z)              # 82
print(pb208.A)              # 208
print(pb208.N)              # 126
print(pb208.element_symbol) # 'Pb'
print(pb208.element_name)   # 'Lead'

# Nucleus is an alias for Nuclide with N-based specification
nucleus = Nucleus(Z=50, N=82)  # Sn-132
```

### Database Discovery

```python
import riplpy

riplpy.load()

# List available sections
print(riplpy.list_sections())
# ['densities', 'fission', 'gamma', 'levels', 'masses', 'optical', 'resonances']

# List databases in a section
print(riplpy.list_databases('masses'))
# ['ame20', 'bskg3', 'd1m', 'deformations', 'density_bskg3', 'density_d1m',
#  'frdm1995', 'frdm2012', 'hfb14', 'hfb27', 'natab', 'ws4']

# Check if a nucleus is in RIPL
n = Nuclide(Z=50, A=132)
print(riplpy.in_ripl(n))
# True

# Find which sections contain a nucleus
print(riplpy.in_sections(n))
# ['densities', 'gamma', 'levels', 'masses']

# Find specific databases containing a nucleus
print(riplpy.in_dbs(n))
# [('densities', 'bsk14_comb'), ('densities', 'bskg3_comb'), ...]
```

### Convenience Functions

RIPLpy provides high-level functions for common operations:

```python
import riplpy

riplpy.load()

# Mass data
mass_excess = riplpy.get_mass(82, 208)                    # Pb-208 mass excess [MeV]
mass_excess = riplpy.get_mass(82, 208, model='frdm12')    # Using FRDM2012 model
entry = riplpy.get_mass_entry(82, 208)                    # Full mass entry

# Level density parameters
ld_params = riplpy.get_level_density(50, 120, model='egsm')  # EGSM model for Sn-120

# Giant Dipole Resonance (RIPL-4 SMLO experiment + systematics by default)
gdr = riplpy.get_gdr(82, 208)                             # GDR parameters for Pb-208
gdr = riplpy.get_gdr(82, 208, model='exp_smlo')           # recommended experimental fit only

# Resonance spacing
res = riplpy.get_resonance(92, 238, wave='s')             # S-wave resonances for U-238

# Fission barriers
barrier = riplpy.get_fission_barrier(92, 235, model='bskg3')  # BSkG3 barrier for U-235

# Optical model potentials
omp = riplpy.get_omp(2405)                                # Get OMP by reference number
omps = riplpy.find_omp('n', 82, 208, E=14.0)              # Find OMPs for n + Pb-208 at 14 MeV
irefs = riplpy.list_omps(projectile='n')                  # List all neutron OMPs
```

### Batch Operations

Process multiple nuclei efficiently:

```python
import riplpy

riplpy.load()

# Get masses for multiple nuclei
nuclei = [(82, 208), (82, 206), (50, 132), (26, 56)]
masses = riplpy.get_masses(nuclei, model='ame20')

# Skip missing nuclei instead of raising errors
masses = riplpy.get_masses(nuclei, model='ame20', skip_missing=True)

# Batch level densities
ld_params = riplpy.get_level_densities(nuclei, model='egsm', skip_missing=True)

# Batch fission barriers
actinides = [(92, 235), (92, 238), (94, 239), (94, 241)]
barriers = riplpy.get_fission_barriers(actinides, model='bskg3', skip_missing=True)
```

### Direct Database Access

For more control, access databases directly:

```python
import riplpy
import riplpy.masses as masses
from riplpy import Nuclide

masses.load(riplpy.get_path())

# Access specific database
ame = masses.db.ame20
frdm = masses.db.frdm2012

# Get entry for a nucleus
n = Nuclide(Z=82, A=208)
entry = ame.get(n)
print(entry.Mexp)  # Experimental mass excess [MeV]
print(entry.Err)   # Uncertainty [MeV]

# Filter databases
pb_isotopes = ame.filter(Z=82)
heavy_nuclei = ame.filter(lambda e: e.n.A > 200)

# Iterate over database
for nuclide, entry in ame.data.items():
    if entry.Mexp is not None:
        print(f"{nuclide.sym}-{nuclide.A}: {entry.Mexp:.3f} MeV")

# Inspect availability, schema, and read/write support after loading a section
info = riplpy.database_info('masses.ame20')
print(info['status'], info['schema']['fields']['Mexp'])
print(info['writable'])

# Read the first streamed record without building a second full-size list
first_record = next(riplpy.iter_records('masses.ame20'), None)
print(first_record)
```

### RIPL-4 Array Datasets

In addition to the scalar parameter tables, the RIPL-4 release ships large
per-nucleus / per-Z **array (spectral/tabular) datasets**.

`riplpy.load()` skips the gamma strength functions, fission paths and
saddle-point level densities. Use `RiplLibrary` (see [Quick start](#quick-start))
or the helpers below for those. The four combinatorial level-density tables are
read one element at a time as you use them. Exporting one of them whole reads
every element, and all four together take about 8 GB of memory.

Every entry is a uniform
`PacketEntry` supporting both `entry['U']` and `entry.U` access plus
the `.as_dict` property and database `to_dataframe()` export:

```python
import riplpy
from riplpy import Nuclide
riplpy.set_path('/path/to/RIPL-4')

# Gamma microscopic strength functions
import riplpy.gamma as gamma
d1m  = gamma.d1m.load_element(Z=26)                       # D1M+QRPA E1, per Z
smlo = gamma.smlo_e1.load_nucleus(Nuclide(Z=82, A=208))   # SMLO E1 photoabsorption
tlo  = gamma.tlo.load_element(Z=34)                       # TLO E1 tables
psf  = gamma.psf.load_category('oslo')                    # experimental PSF database

# Fission paths and saddle-point level densities
import riplpy.fission as fission
paths = fission.hfbpath.load_d1m()                   # HFB-D1M fission paths
rmf   = fission.rmf.load_axial()                     # RMF axial paths
nld   = fission.nld_fis.load('Max1')                 # saddle-point NLD

# Combinatorial level densities
import riplpy.densities as densities
comb  = densities.bsk14_comb.load_element(Z=26)      # BSk14 combinatorial NLD

# Optical model potentials — select by incident particle (n, p, d, t, He3, alpha)
import riplpy.optical as optical
optical.load()
omps   = optical.find_for_reaction('alpha', Z=26, A=56, E=20.0)  # alpha-OMPs for Fe-56
atomki = optical.atomki.load_nucleus(26, 56)         # ATOMKI / TALYS alphaomp9 alpha-OMP

# Every array DB exports uniformly for ML pipelines:
df = d1m.to_dataframe()
records = d1m.to_list()
```

See [CATALOG.md](https://github.com/mrmumpow/riplpy/blob/main/CATALOG.md) for the
human-readable dataset/reader map and
[SCHEMA.json](https://github.com/mrmumpow/riplpy/blob/main/SCHEMA.json) for a
machine-readable field/units catalog.

### Writing & Exporting Data

Every loaded database supports the same export methods. Native ASCII writing
is available only for formats with a writer; use `database_info()` to check
support. Calling `save()` on a read-only database raises `NotImplementedError`.
CSV, JSON, records, DataFrame, and NumPy exports are available independently
of native ASCII writing.

```python
import riplpy
riplpy.load()

db = riplpy.get_database('masses.ame20')          # any database works

# 1) Native RIPL ASCII (round-trip)
db.save('ame20_copy.dat')

# 2) Spreadsheet-friendly CSV (lists are stringified)
db.to_csv('ame20.csv')

# 3) JSON for general tooling
db.to_json('ame20.json', indent=2)

# 4) pandas DataFrame (Z, A, symbol always come first; array fields stay
#    as native Python lists). Requires the [dataframe] extra.
df = db.to_dataframe()
df.to_parquet('ame20.parquet')                    # if you have pyarrow

# 5) numpy array (Z, A, symbol first). Requires the [numpy] extra.
arr  = db.to_numpy()                              # structured (record) array
arr['Mexp']                                       # -> float64 column
X, cols = db.to_numpy(structured=False)           # dense float64 feature matrix

# 6) Plain list of dicts (Nuclide -> {Z, A, symbol})
records = db.to_list()                            # nested structures preserved
flat    = db.to_flat_list()                       # nested -> dotted keys
first_record = next(db.iter_records(), None)       # iterator, no full list

# Top-level convenience for ML/AI pipelines: one call, any section
df   = riplpy.to_dataframe('fission.bskg3_barriers')   # [dataframe] extra
arr  = riplpy.to_numpy('resonances.swave')             # [numpy] extra
rec  = riplpy.to_records('resonances.swave')           # no extra needed
```

Exports retain repeated fits by default and include zero-based occurrence
identifiers for those fits. Use `all_fits=False` when you want the primary
fit for each key. Native resonance saves preserve the loaded release
layout, even under a new filename. Pass `format='ripl3'` or
`format='ripl4'` to request a conversion.

`save()` keeps the layout of the file that a table was read from. A table that
is saved unchanged gives the same bytes as that file. After an edit only the
rows of the changed entries differ: comments, column titles, spacing, number
notation and line ends stay as they were, and new or changed rows are written
in RIPLpy's layout. A table that was put together from several files, such as
the discrete levels of all elements, or that was not read from a file, is
written in RIPLpy's layout. CSV, JSON and the other exports cannot be read back
into a table.

For ML/AI feature engineering, `to_dataframe` and `to_numpy` are the two
primary forms — a labeled table or a raw array:

```python
import numpy as np
import riplpy
riplpy.load()

# (a) Scalar table -> DataFrame or feature matrix
db = riplpy.get_database('masses.ame20')
df = db.to_dataframe()                  # pandas: df['Mexp'], df['n.Z'], ...
X, cols = db.to_numpy(structured=False) # numpy: dense (n_nuclei, n_features)

# (b) Spectral table -> stacked (n_nuclei, n_energy) array for training
import riplpy.gamma as gamma
fe  = gamma.d1m.load_element(Z=26)      # per-Z D1M+QRPA E1 strengths
arr = fe.to_numpy()                     # arr['fE1'] is an object column of lists
spectra = np.stack(arr['fE1'])          # (n_iron_isotopes, 300) float matrix
energy  = np.asarray(arr['U'][0])       # shared 0.1-30 MeV grid
# `spectra` (and the matching DataFrame, fe.to_dataframe()) feed a model directly
```

> The DataFrame exporters need `pip install ".[dataframe]"` and the numpy
> exporters need `pip install ".[numpy]"`; the CSV/JSON/list/ASCII exporters
> have no optional dependencies.

Filter, then write a derived subset back out as ASCII (round-trips through
the section's writer):

```python
import riplpy
import riplpy.masses as masses
masses.load(riplpy.get_path())

heavy = masses.db.ame20.filter(lambda e: e.n.A > 200)
heavy.save('ame20_heavy_only.dat')                # native ASCII, same format

import riplpy.fission as fission
fission.load(riplpy.get_path())
high = fission.db.bskg3_barriers.filter(
    lambda e: e.inner['E[MeV]'] > 7.0
)
high.to_csv('bskg3_high_inner.csv')
```

The gamma-strength `gsf` database can also write per-element or per-nucleus
files (useful when staging a customized RIPL tree on disk):

```python
import riplpy.gamma as gamma
gamma.load(riplpy.get_path(), include_heavy=True)
gamma.db.gsf.save_all('out/gsf_by_Z')             # one file per element (zNNN.dat)
gamma.db.gsf.save_entries_by_Z('out/gsf_by_nuc')  # one file per nucleus
```

And the per-element loaders that back the heavy spectral datasets are also
fully exportable — they expose the same uniform `to_dataframe()` /
`to_list()` interface as the scalar tables:

```python
import riplpy.densities as densities
fe = densities.bsk14_comb.load_element(Z=26)
fe.to_dataframe().to_csv('bsk14_fe.csv', index=False)
fe.to_json('bsk14_fe.json')
```

## Section-Specific Usage

Each section has its own README with detailed examples:

- [Masses Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/masses/README.md) - Evaluated masses and mass models
- [Densities Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/densities/README.md) - Level density parameters
- [Fission Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/fission/README.md) - Fission barrier data
- [Gamma Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/gamma/README.md) - GDR and gamma strength functions
- [Levels Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/levels/README.md) - Discrete nuclear levels
- [Resonances Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/resonances/README.md) - Neutron resonance data
- [Optical Section](https://github.com/mrmumpow/riplpy/blob/main/riplpy/optical/README.md) - Optical model potentials

## Examples

### Calculate Q-values

```python
import riplpy

riplpy.load()

# Neutron mass excess in MeV
NEUTRON_MASS_EXCESS = 8.071

def capture_q_value(Z_target, A_target):
    """Calculate Q-value for (n,gamma) capture reaction."""
    m_target = riplpy.get_mass(Z_target, A_target)
    m_product = riplpy.get_mass(Z_target, A_target + 1)
    # Q = M_target + M_n - M_product (gamma has zero mass)
    return m_target + NEUTRON_MASS_EXCESS - m_product

# Calculate Q-value for 208Pb(n,gamma)209Pb
q = capture_q_value(82, 208)
print(f"Q-value for Pb-208(n,g): {q:.3f} MeV")

# Calculate Q-value for a (p,n) reaction: 56Fe(p,n)56Co
def pn_q_value(Z, A):
    """Calculate Q-value for (p,n) reaction."""
    m_target = riplpy.get_mass(Z, A)
    m_proton = riplpy.get_mass(1, 1)
    m_residual = riplpy.get_mass(Z + 1, A)
    m_neutron = NEUTRON_MASS_EXCESS
    return (m_target + m_proton) - (m_residual + m_neutron)

q_pn = pn_q_value(26, 56)
print(f"Q-value for Fe-56(p,n)Co-56: {q_pn:.3f} MeV")
```

### Compare Mass Models

```python
import riplpy

riplpy.load()

# Compare mass predictions for neutron-rich Sn isotopes
models = ['ame20', 'frdm12', 'hfb27']
isotopes = [(50, A) for A in range(120, 140)]

for Z, A in isotopes:
    values = []
    for model in models:
        try:
            m = riplpy.get_mass(Z, A, model=model)
            values.append(f"{m:8.3f}")
        except:
            values.append("    N/A ")
    print(f"Sn-{A}: " + " | ".join(values))
```

### Find Optical Potentials for a Reaction

```python
import riplpy

riplpy.load()

# Find all neutron OMPs valid for U-238 at 1 MeV
potentials = riplpy.find_omp('n', Z=92, A=238, E=1.0)

print(f"Found {len(potentials)} potentials for n + U-238 at 1 MeV:")
for pot in potentials[:5]:  # Show first 5
    print(f"  iref={pot.iref}: {pot.header.author[:40]}...")
    print(f"    Model: {pot.flags.model_name}, E: {pot.validity.E_min}-{pot.validity.E_max} MeV")
```

## Requirements

- Python 3.10+
- `fortranformat`
- `pandas` (optional, for `to_dataframe()`; install via the `dataframe` extra)
- `numpy` (optional, for `to_numpy()`; install via the `numpy` extra)

Install the required dependencies with `pip install .`, and the optional
DataFrame/array exporters with `pip install ".[dataframe,numpy]"` (or
`pip install ".[all]"`).

## Author

Matthew Mumpower ([matthew@mumpower.net](mailto:matthew@mumpower.net))

## License

Distributed under the BSD-3 License. See `LICENSE.txt` for details.
