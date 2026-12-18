# Resonances Section

Neutron resonance parameters for s-wave and p-wave capture.

## Overview

The resonances section provides average resonance parameters from neutron capture measurements, including:

- **S-wave (l=0)** - Average s-wave resonance spacing and strength functions
- **P-wave (l=1)** - Average p-wave resonance spacing and strength functions

These parameters are essential for calculating neutron capture cross sections and level densities at the neutron separation energy.

## Quick Start

```python
import riplpy
import riplpy.resonances as resonances
from riplpy import Nuclide

# Load resonance data
resonances.load(riplpy.get_path())

# Get s-wave parameters for U-238
u238 = Nuclide(Z=92, A=238)
swave = resonances.db.swave.get(u238)

print(f"U-238 s-wave resonance spacing: {swave.D:.2f} eV")
print(f"Neutron strength function: {swave.Str:.4f} × 10^-4")
```

## Available Databases

| Database | Attribute | Description |
|----------|-----------|-------------|
| S-wave | `swave` | S-wave (l=0) resonance parameters (324 nuclides in RIPL-4) |
| P-wave | `pwave` | P-wave (l=1) resonance parameters (248 nuclides in RIPL-4; 118 in RIPL-3, with 119 source records) |

## Examples

### Basic Resonance Parameters

```python
import riplpy
import riplpy.resonances as resonances
from riplpy import Nuclide

resonances.load(riplpy.get_path())

# Get resonance parameters for Fe-56
fe56 = Nuclide(Z=26, A=56)
swave = resonances.db.swave.get(fe56)

print(f"Fe-56 s-wave resonance parameters:")
print(f"  Target spin I_0: {swave.Io}")
print(f"  Neutron binding energy: {swave.Bn:.3f} MeV")
print(f"  Resonance spacing D_0: {swave.D:.2f} ± {swave.Derr:.2f} eV")
print(f"  Strength function S_0: {swave.Str:.4f} ± {swave.Serr:.4f} × 10^-4")
print(f"  Radiative width Γ_γ: {swave.Gam:.4f} ± {swave.Gerr:.4f} eV")
```

### Compare S-wave and P-wave

```python
import riplpy
import riplpy.resonances as resonances
from riplpy import Nuclide

resonances.load(riplpy.get_path())

# Compare s-wave and p-wave for various nuclei
nuclei = [
    (26, 56, "Fe-56"),
    (82, 208, "Pb-208"),
    (92, 238, "U-238"),
]

print("S-wave vs P-wave resonance spacing:")
print(f"{'Nucleus':>10} {'D_0 (eV)':>12} {'D_1 (eV)':>12} {'Ratio':>8}")

for Z, A, name in nuclei:
    n = Nuclide(Z=Z, A=A)
    try:
        swave = resonances.db.swave.get(n)
        D0 = swave.D
    except KeyError:
        D0 = None

    try:
        pwave = resonances.db.pwave.get(n)
        D1 = pwave.D
    except KeyError:
        D1 = None

    if D0 and D1:
        ratio = D0 / D1
        print(f"{name:>10} {D0:12.2f} {D1:12.2f} {ratio:8.2f}")
    elif D0:
        print(f"{name:>10} {D0:12.2f} {'N/A':>12} {'---':>8}")
```

### Neutron Strength Functions

```python
import riplpy
import riplpy.resonances as resonances
from riplpy import Nuclide

resonances.load(riplpy.get_path())

# S-wave strength function systematics
print("S-wave neutron strength functions:")
print(f"{'Nucleus':>10} {'S_0 (×10^-4)':>15}")

for Z in [26, 28, 29, 50, 82, 92]:
    for A in range(Z*2, Z*3, 4):  # Rough range
        n = Nuclide(Z=Z, A=A)
        try:
            swave = resonances.db.swave.get(n)
            print(f"{n.sym}-{n.A:3d}:   {swave.Str:15.4f}")
        except KeyError:
            pass
```

### Level Density from Resonance Spacing

The reciprocal of the s-wave spacing, `1 / D₀`, gives the level density
summed over the spin and parity channels populated by s-wave capture. For
a target with spin `I₀` and parity `π₀`, those channels in the compound
nucleus have spin `I₀ ± 1/2` (only `1/2` for `I₀ = 0`) and parity `π₀`.
Inferring the total level density requires a spin and parity distribution.

```python
from riplpy import Nuclide, resonances

resonances.load()
target = Nuclide(Z=26, A=56)
entry = resonances.db.swave.get(target)
if entry.D is not None and entry.D > 0:
    accessible_density = 1e6 / entry.D  # D is in eV; density is in MeV^-1
    print(f"Fe-57 at B_n = {entry.Bn:.3f} MeV: "
          f"{accessible_density:.2f} levels/MeV in the s-wave channels")
```

### Radiative Widths

```python
import riplpy
import riplpy.resonances as resonances
from riplpy import Nuclide

resonances.load(riplpy.get_path())

# Average radiative widths
print("Average radiative widths:")
print(f"{'Nucleus':>10} {'Γ_γ (eV)':>12} {'Uncertainty':>12}")

for Z, A in [(26, 56), (28, 60), (50, 120), (82, 208), (92, 238)]:
    n = Nuclide(Z=Z, A=A)
    try:
        swave = resonances.db.swave.get(n)
        if swave.Gam is None:
            continue
        print(f"{n.sym}-{n.A:3d}:   {swave.Gam:12.4f} {swave.Gerr if swave.Gerr is not None else 0.0:12.4f}")
    except KeyError:
        pass
```

### Filter by Properties

```python
import riplpy
import riplpy.resonances as resonances

resonances.load(riplpy.get_path())

# Find nuclei with large resonance spacing (sparse spectrum)
large_spacing = resonances.db.swave.filter(
    lambda e: e.D is not None and e.D > 10_000  # D > 10 keV
)
print(f"Nuclei with D_0 > 10 keV: {len(large_spacing.data)}")

for n, entry in list(large_spacing.data.items())[:5]:
    print(f"  {n.sym}-{n.A}: D_0 = {entry.D:.0f} eV")

# Find nuclei with large strength function (s-wave giant resonance)
large_S0 = resonances.db.swave.filter(
    lambda e: e.Str is not None and e.Str > 2.0
)
print(f"\nNuclei with S_0 > 2 × 10^-4: {len(large_S0.data)}")

for n, entry in list(large_S0.data.items())[:5]:
    print(f"  {n.sym}-{n.A}: S_0 = {entry.Str:.2f} × 10^-4")
```

## Entry Fields

### S-wave / P-wave Entry (RIPL-4)

S-wave and P-wave share the same record schema; the `L` field distinguishes
them (0 = s, 1 = p). RIPL-3 values are the primary set; the BNL/Mughabghab
2018 values are exposed as parallel `_BNL` columns.

| Field | Description |
|-------|-------------|
| `n` | Target nuclide |
| `sym` | Element symbol of target nucleus |
| `L` | Angular momentum of incident neutron (0 = s-wave, 1 = p-wave) |
| `Io` | Spin of the target ground state |
| `parity` | Parity of the target ground state (`+`/`-`) |
| `Bn` | Neutron binding energy [MeV] |
| `D` / `Derr` | Average resonance spacing and uncertainty (RIPL-3) [eV] |
| `Gam` / `Gerr` | Average radiative width and uncertainty (RIPL-3) [eV] |
| `Str` / `Serr` | Neutron strength function and uncertainty (RIPL-3) [×10^-4] |
| `reference` | Original RIPL-3 source/reference key; `None` for RIPL-4-only rows |
| `estimated_from_D1` | True when RIPL-3 marks s-wave spacing `D0` and its uncertainty as estimated from `D1` |
| `D_BNL` / `D_BNL_err` | Mughabghab (2018) BNL resonance spacing [eV] |
| `Gam_BNL` / `Gam_BNL_err` | Mughabghab (2018) BNL radiative width [eV] |
| `Str_BNL` / `Str_BNL_err` | Mughabghab (2018) BNL strength function [×10^-4] |

The RIPL-3 p-wave source contains two records for Ca-40. The usual
`db.pwave.get(nuclide)` lookup returns the last row for compatibility with the
single-entry database API. Use `db.pwave.get_fits(nuclide)` to retrieve every
source record in file order, including its original `reference` key.

## Writing & Exporting

S-wave and p-wave resonance databases support the standard export
interface plus a native ASCII writer:

```python
import riplpy
import riplpy.resonances as resonances
resonances.load(riplpy.get_path())

# Native ASCII round-trip keeps the loaded format under any filename.
resonances.db.swave.save('resonances_swave.dat')

# Explicit conversion when a downstream tool expects RIPL-4.
resonances.db.swave.save('resonances_l0_ripl4.dat', format='ripl4')

# Machine-readable exports
resonances.db.swave.to_csv('swave.csv')
resonances.db.swave.to_json('swave.json')
df = resonances.db.swave.to_dataframe()

# Filter then save (only nuclei with a measured radiative width)
gam_measured = resonances.db.swave.filter(
    lambda e: e.Gam is not None and e.Gam > 0
)
gam_measured.to_csv('swave_with_gam.csv')
```

Keep a native RIPL-3 copy to preserve source references and the
`estimated_from_D1` flag when converting to the RIPL-4 layout.

## Using with Main API

```python
import riplpy

riplpy.load()

# Get resonance parameters
res = riplpy.get_resonance(92, 238, wave='s')
print(f"D_0 = {res.D} eV")

# Batch operations
nuclei = [(26, 56), (50, 120), (82, 208)]
resonances_dict = riplpy.get_resonances(nuclei, wave='s', skip_missing=True)
```

## Physical Background

Average resonance parameters describe the statistical properties of neutron-induced compound nucleus resonances near the neutron separation energy.

**S-wave (l=0):**
- No centrifugal barrier
- Dominant at thermal energies
- Spacing D_0 inversely proportional to level density

**P-wave (l=1):**
- Centrifugal barrier suppresses thermal capture
- Becomes important at higher energies
- Generally D_1 < D_0 (more levels)

**Strength Function:**
The neutron strength function S_l is defined as:
```
S_l = ⟨Γ_n^l⟩ / D_l
```
where ⟨Γ_n^l⟩ is the average reduced neutron width. It shows systematic variations with mass number due to nuclear structure effects.
