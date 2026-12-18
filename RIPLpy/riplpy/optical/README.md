# Optical Section

Optical model potentials for nuclear reaction calculations.

## Overview

The optical section provides access to the RIPL optical model potential (OMP) library, containing 587 parameterizations for various projectile-target combinations. Optical potentials are essential for calculating elastic scattering, absorption cross sections, and transmission coefficients.

**Available Databases:**
- **index** - Metadata for the potentials (587 entries)
- **potentials** - Full OMP parameters (587 potentials)
- **deformations** - Excited-level deformation parameters (1643 rows for 1423 levels)
- **references** - Bibliographic references (147 references)

All three come from `optical/om-summary-2026/`. The index identifies papers by
their number in the reference list published with it, so the two are never taken
from different folders. The older files in `optical/om-data/` are read only when
the 2026 files are absent. There the index does not match the reference list,
three potentials (2417, 5417 and 5420) are missing, and seven others differ.
`optical.load()` warns when the files it reads do not match.

**Supported Projectiles:**
- Neutrons (n)
- Protons (p)
- Deuterons (d)
- Tritons (t)
- Helions (³He)
- Alphas (α)

**Model Types:**
- Spherical (imodel=0): 461 potentials
- Rigid Rotor (imodel=1): 99 potentials
- Vibrational (imodel=2): 10 potentials
- Soft Rotor (imodel=3): 7 potentials
- Rigid-Soft (imodel=4): 7 potentials
- Soft Deformed (imodel=5): 3 potentials

## Quick Start

```python
import riplpy
import riplpy.optical as optical

# Load optical database
optical.load(riplpy.get_path())

# Get a specific potential by its number (iref)
pot = optical.db.potentials.get(2405)
print(f"Potential iref=2405:")
print(f"  Author: {pot.header.author}")
print(f"  Projectile: {pot.projectile}")
print(f"  Valid energy: {pot.validity.E_min}-{pot.validity.E_max} MeV")
```

## Examples

### Find Potentials for a Reaction

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Find neutron OMPs for Pb-208 at 14 MeV
matches = optical.db.potentials.find_for_reaction('n', Z=82, A=208, E=14.0)

print(f"Found {len(matches)} potentials for n + Pb-208 at 14 MeV:")
for pot in matches[:5]:
    print(f"  iref={pot.iref}: {pot.header.author[:40]}")
    print(f"    Model: {pot.flags.model_name}")
    print(f"    E range: {pot.validity.E_min:.1f}-{pot.validity.E_max:.1f} MeV")
```

### Spherical OMP Parameters

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get Koning-Delaroche global potential (iref=2405)
pot = optical.db.potentials.get(2405)

print(f"Koning-Delaroche neutron potential (iref=2405):")
print(f"  Valid for Z: {pot.validity.Z_min}-{pot.validity.Z_max}")
print(f"  Valid for A: {pot.validity.A_min}-{pot.validity.A_max}")
print(f"  Energy range: {pot.validity.E_min}-{pot.validity.E_max} MeV")
print(f"  Relativistic: {pot.flags.is_relativistic}")
print(f"  Dispersive: {pot.flags.uses_dispersion}")

# Access potential components
print(f"\nPotential has {len(pot.components)} components:")
for comp in pot.components:
    print(f"  {comp.name}: {len(comp.energy_ranges)} energy range(s)")
```

### Coupled-Channel Potentials

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Filter to rigid rotor (coupled-channel) potentials
cc_db = optical.db.potentials.filter_coupled_channel()
print(f"Found {len(cc_db.data)} coupled-channel potentials")

# Get a rigid rotor potential for actinides
rr_pots = optical.db.potentials.filter_by_model(1)  # imodel=1 = rigid rotor
print(f"\nRigid rotor potentials: {len(rr_pots.data)}")

# Look at one in detail
for iref, pot in list(rr_pots.data.items())[:1]:
    print(f"\niref={iref}: {pot.header.author}")
    print(f"  Number of isotopes: {pot.n_isotopes}")
    for iso in pot.isotopes[:2]:
        print(f"  Isotope Z={iso.Z}, A={iso.A}:")
        print(f"    Deformations (beta2, beta4, ...): {iso.deformations}")
        print(f"    Levels: {len(iso.levels)}")
```

### Filter by Projectile and Target

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get all proton potentials
proton_db = optical.db.potentials.filter_by_projectile('p')
print(f"Proton potentials: {len(proton_db.data)}")

# Get potentials valid for U-238
u238_db = optical.db.potentials.filter_by_target(Z=92, A=238)
print(f"Potentials for U-238: {len(u238_db.data)}")

# Combine filters: neutron potentials for actinides
actinide_n = optical.db.potentials.filter_by_projectile('n')
actinide_n = actinide_n.filter_by_target(Z=92)
print(f"Neutron potentials for Z=92: {len(actinide_n.data)}")
```

### Access Potential Coefficients

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get a potential and examine its Woods-Saxon parameters
pot = optical.db.potentials.get(2405)

# Real volume potential (component 0)
real_vol = pot.components[0]
print(f"{real_vol.name} parameters:")

# Each EnergyRange covers E < `epot` MeV.
for i, erange in enumerate(real_vol.energy_ranges):
    print(f"\n  Energy range {i}: E < {erange.epot} MeV")

    # Radius and diffuseness leading coefficients and strength coefficients.
    rco = erange.radius
    print(f"    r0 = {rco.r0:.4f} fm")

    # Diffuseness coefficients
    aco = erange.diffuseness
    print(f"    a0 = {aco.a0:.4f} fm")

    print(f"    Strength coefficients: {erange.strength.values}")
```

### Deformation Parameters

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get every tabulated deformation of Pu-239
entries = optical.db.deformations.get_for_nucleus(94, 239)
print(f"Pu-239 deformation entries: {len(entries)}")

for entry in entries[:5]:
    par = '+' if entry.parity > 0 else '-'
    spin = entry.spin if entry.spin is not None else '?'
    print(f"  Ex={entry.Ex:.4f} MeV, J={spin}{par}, L={entry.L}, beta={entry.beta:.4f}")
```

A level can have several rows, one for each measurement. `get_all(Z, A, Ex, L)`
and `get_for_nucleus(Z, A)` return all of them. `get(key)` returns the first
row in the source file, which is not a recommended value.

### Bibliographic References

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get an entry of the reference list. Its number is not the iref of a potential,
# whose own reference is in optical.db.potentials.get(iref).header.
ref = optical.db.references.get(100)
print(f"Reference 100:")
print(f"  Citation: {ref.citation}")
print(f"  First author: {ref.first_author}")
print(f"  Year: {ref.year}")

# Search for references by author
koning_refs = optical.db.references.search_by_author("Koning")
print(f"\nReferences by Koning: {len(koning_refs.data)}")
```

### Modified Potentials

```python
import riplpy
import riplpy.optical as optical

# Load modified potentials (corrections to main database)
mod_db = optical.load_modified_potentials(riplpy.get_path())
print(f"Modified potentials: {len(mod_db.data)}")
print(f"Reference numbers: {sorted(mod_db.irefs)}")

# Load main database with modifications applied
db = optical.load_with_modifications(riplpy.get_path())
print(f"Total potentials (with modifications): {len(db.data)}")
```

Some of these files are older than the 2026 library. Applying them returns K of
the W-183 ground-state band in potential 1481 from 1/2 to 0. Compare the two
versions before using `load_with_modifications()`.

Potential 4610 in the 2026 library has K = 1/2 for W-182 and K = 0 for W-183.
The spins of the levels listed there, and potential 610, indicate the reverse.
RIPLpy returns the values as printed.

### Database Statistics

```python
import riplpy
import riplpy.optical as optical

optical.load(riplpy.get_path())

# Get database summary
print(optical.db.potentials.info())
```

### Interpret Potential Coefficients

RIPLpy returns the tabulated coefficients. To evaluate a potential, apply the
functional form specified by the RIPL flags and use the projectile energy and
target nucleus. For example, reference 2405 uses the Koning form. Its first
strength coefficient is 59.30 MeV and its second coefficient multiplies the
target mass number. The real-volume depth for neutrons on Pb-208 at 14 MeV
evaluates to about 43.35 MeV.

See the [RIPL optical format](https://github.com/IAEA-NDS/RIPL-4/blob/main/optical/om-data/om-parameter-u.readme)
for the formulas. To read the later file that adds potentials 1490 and 4490, pass its full path
(`optical/om-summary-2026/om-parameter-u-latest.dat` relative to the data root)
to `optical.omp.load(file_path=...)`.

## Entry Fields

### Spherical OMP
| Field | Description |
|-------|-------------|
| `iref` | Number of the potential. The references have their own numbers. |
| `header` | Author, title, reference info |
| `validity` | Z, A, E ranges of validity |
| `flags` | Model type, relativistic, dispersive flags |
| `components` | 6 potential components (V, W, Vso, Wso, etc.) |
| `coulomb` | Coulomb parameters |

### Coupled-Channel OMP
| Field | Description |
|-------|-------------|
| `iref` | Number of the potential. The references have their own numbers. |
| `header` | Author, title, reference info |
| `validity` | Z, A, E ranges of validity |
| `flags` | Model type flags |
| `components` | Potential components |
| `isotopes` | List of isotope-specific data |
| `n_isotopes` | Number of isotopes |

### Deformation Entry
| Field | Description |
|-------|-------------|
| `Z`, `A` | Nuclide |
| `Ex` | Excitation energy [MeV] |
| `spin`, `parity` | Level quantum numbers |
| `L` | Deformation order (2=quadrupole, 3=octupole) |
| `beta` | Deformation parameter |
| `reference` | Data source |

## Writing & Exporting

The optical-model databases (potentials, deformations, references) all
support the standard export interface:

```python
import riplpy
import riplpy.optical as optical
optical.load(riplpy.get_path())

# CSV / JSON / DataFrame exports for any optical database
optical.db.potentials.to_csv('potentials.csv')
optical.db.potentials.to_json('potentials.json')
df = optical.db.potentials.to_dataframe()
optical.db.deformations.to_csv('deformations.csv')
optical.db.references.to_json('references.json')

# Filter then export a tailored subset (e.g. all neutron potentials)
neutron = optical.db.potentials.filter_by_projectile('n')
neutron.to_csv('neutron_omps.csv')

# ATOMKI alpha-OMP per-nucleus profiles (each potential is a single
# AtomkiAlphaPotential object, not a Database, so use as_dict to export)
fe = optical.atomki.load_nucleus(26, 56)
import json
with open('atomki_fe56.json', 'w') as fp:
    json.dump({'Z': fe.Z, 'A': fe.A, 'r': fe.r, 'U_real': fe.U_real}, fp)
```

## Using with Main API

```python
import riplpy

riplpy.load()

# Convenience functions
pot = riplpy.get_omp(2405)
potentials = riplpy.find_omp('n', 82, 208, E=14.0)
irefs = riplpy.list_omps(projectile='n')
deforms = riplpy.get_deformations(94, 239)   # every row for Pu-239
ref = riplpy.get_omp_reference(100)          # number in the reference list, not iref
```

## Physical Background

The optical model describes nuclear scattering using a complex potential:
```
U(r) = V(r) + iW(r) + V_so(r)·(l·s) + iW_so(r)·(l·s) + V_C(r)
```

**Components:**
- Real central potential V(r): Attractive, creates bound states
- Imaginary potential W(r): Accounts for absorption into compound nucleus
- Spin-orbit terms: Responsible for spin-dependent scattering
- Coulomb potential V_C: For charged projectiles

**Woods-Saxon Form:**
```
f(r) = 1 / (1 + exp((r - R)/a))
```
where R = r₀A^(1/3) and a is the diffuseness.

**Coupled-Channel:**
For deformed nuclei, the potential couples different angular momentum states, requiring a coupled-channel treatment with nuclear deformation parameters β₂, β₄, etc.
