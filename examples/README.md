# Phonon Kit Examples

This directory contains practical examples using real Phonopy and ABINIT data.

## Available Examples

### 1. Mode Decomposition (`mode_decomposition.py`)
**What it does:** Loads real phonon data and performs complete analysis

**Key features:**
- Load phonon modes from phonopy YAML file
- Display mode summary with frequencies
- Filter modes by frequency
- Generate thermal displacements at 300K
- Export to MCIF format for visualization

**Run it:**
```bash
python examples/mode_decomposition.py
```

**Output:**
- Console output with mode information
- MCIF file for visualization in VESTA

### 2. Supercell Analysis (`supercell_analysis.py`)
**What it does:** Demonstrates supercell construction and q-point analysis

**Key features:**
- Build supercells from primitive cells
- Check q-point commensurability
- Apply phase factors to modes

**Run it:**
```bash
python examples/supercell_analysis.py
```

### 3. ABINIT PHBST Modes (`phbst_modes.py`)

Print the frequencies, in THz, at selected q-points in a PHBST file.
Run these examples from the PhononKit repository root with `uv` and `curl`.

#### Single q-point: 1T-MoS₂

Without `--q`, the script prints the first stored q-point. Symphon's
1T-MoS₂ sample contains only Γ.

```bash
sample_dir=$(mktemp -d)
curl -fsSL -o "$sample_dir/run_PHBST.nc" \
  https://raw.githubusercontent.com/mailhexu/symphon/26605e2b7e0a62ba0a2317ca63163e900d7db002/examples/1_basic_anaddb/MoS2_1T/run_PHBST.nc
uv run --locked --extra phbst python examples/phbst_modes.py "$sample_dir/run_PHBST.nc"
```

```text
MoS2: 3 atoms, 9 modes (stored q-points: 1)

Requested q (reduced coordinates): (0, 0, 0)
q-point 0 (reduced coordinates): (0, 0, 0)
Band  Frequency (THz)
   1           0.0000
```

The table shows three zero-frequency acoustic modes and six optical modes
from 6.4001 to 11.3152 THz.

#### Multiple q-points: Symphon band path

Pass `--q QX QY QZ` once per target in reduced reciprocal coordinates. The
script finds the closest stored q-point by Euclidean distance in those
coordinates, without wrapping or interpolation. Ties select the first
occurrence in the file.

```bash
sample_dir=$(mktemp -d)
curl -fsSL -o "$sample_dir/LAO_PHBST.nc" \
  https://raw.githubusercontent.com/mailhexu/symphon/26605e2b7e0a62ba0a2317ca63163e900d7db002/examples/4_multi_kpoint_anaddb/LAO_PHBST.nc
uv run --locked --extra phbst python examples/phbst_modes.py "$sample_dir/LAO_PHBST.nc" \
  --q 0 0 0 --q 0 0.49 0 --q 0.5 0.5 0
```

The targets select Γ, X, and M, respectively, in Symphon's 172-point sample.
The script prints 15 bands at each match. Excerpt showing the near-X target
snapping to the stored X point:

```text
Requested q (reduced coordinates): (0, 0.49, 0)
q-point 20 (reduced coordinates): (0, 0.5, 0)
Band  Frequency (THz)
   1          -0.9849
```

Negative values denote imaginary frequencies. The file records the composition
as `AlO3Y` despite its upstream filename. To use your own PHBST file, pass its
path instead of downloading either sample.

### 4. Project a Distortion onto All Commensurate PHBST Modes

Use the `LAO_PHBST.nc` downloaded in the [multi-q example above](#multiple-q-points-symphon-band-path):

```bash
uv run --locked --extra phbst python examples/phbst_project_distortion.py "$sample_dir/LAO_PHBST.nc"
```

The script makes a 1×2×1 supercell and shifts the same basis atom by
`+0.03 Å` and `−0.01 Å` in the two cells. It projects the difference
between the distorted and reference structures without receiving any
q-point coordinates or indices. The uniform and alternating components
have amplitudes of `0.01 Å` and `0.02 Å`, so their squared weights are 20%
at Γ and 80% at X.

```text
Projecting 10 atoms onto 2 commensurate q-points
q = (0, 0, 0): 20.00% of squared mass-weighted distortion
q = (0, 0.5, 0): 80.00% of squared mass-weighted distortion
Relative mass-weighted reconstruction residual: 6.28e-16
```

The full output includes each band's frequency and complex projection
coefficient `Q` in `Å√amu`.

To read your own distorted structure instead:

```bash
uv run --locked --extra phbst python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted distorted.extxyz
```

For an unstrained cell, the script infers the integer supercell matrix.
Atoms may be in any order: it matches each reference atom to one distorted
atom of the same element by minimizing the total periodic distance. Use
structures with the same composition and origin; large displacements that
exchange equivalent sites can make the correspondence ambiguous.

#### Strained supercells

Give the integer matrix of the reference supercell **before applying strain**.
Pass its nine entries in row-major order. For example, for the non-diagonal
reference matrix `[[1, 0, 0], [1, 2, 0], [0, 0, 1]]`:

```bash
uv run --locked --extra phbst python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted strained.extxyz --supercell-matrix 1 0 0 1 2 0 0 0 1
```

The script maps the distorted fractional coordinates into the reference
cell before matching atoms. This removes homogeneous stretch and shear
from the projection. The coefficients describe the remaining internal
distortion in the PHBST reference basis, not modes recalculated at strain.

The PHBST must explicitly contain one full band set per q-point commensurate
with the reference matrix, modulo reciprocal lattice vectors. The band-path
sample covers 1×2×1 but lacks a required q-point for 2×2×1.

## Data Files

The `data/` directory contains real phonopy YAML files:

- **phonopy.yaml**: PbTiO3 (Lead Titanate) phonon data
  - 5 atoms per primitive cell
  - 15 phonon modes
  - Includes force constants and eigenvectors

You can use your own phonopy YAML files by replacing the path in the examples.

## Requirements

Install phononkit first:
```bash
pip install phononkit
```

Or install from source:
```bash
cd /path/to/phonon_kit
pip install -e .
```

## Quick Start

The fastest way to get started:

```python
from phononkit import load_from_phonopy_yaml
from phononkit import generate_thermal_structure

# Load your data
structure, modes = load_from_phonopy_yaml('path/to/phonopy_params.yaml')

# Generate thermal structure at 300K
thermal = generate_thermal_structure(modes, temperature=300.0)

# Save it
from ase.io import write
write('thermal.vasp', thermal)
```

## Visualization

### MCIF Files
MCIF files can be opened in:
- **VESTA** (recommended): https://jp-minerals.org/vesta/
- **Jmol**: http://jmol.sourceforge.net/
- **Ovito**: https://www.ovito.org/

### VASP Files
VASP POSCAR files can be viewed in:
- VESTA
- ASE GUI: `ase gui thermal.vasp`
- Any crystallographic viewer

## Customizing Examples

### Using Your Own Data

Replace the path in the examples:
```python
# Change this line
yaml_path = Path(__file__).parent / "data" / "phonopy.yaml"

# To your own data file
yaml_path = Path("/path/to/your/phonopy_params.yaml")
```

### Changing Temperature

Modify the temperature parameter:
```python
# Room temperature
thermal = generate_thermal_structure(modes, temperature=300.0)

# High temperature
thermal = generate_thermal_structure(modes, temperature=800.0)

# Low temperature
thermal = generate_thermal_structure(modes, temperature=50.0)
```

### Filtering Different Modes

Filter by frequency range:
```python
# Only acoustic modes (< 3 THz)
acoustic = modes.filter_by_frequency(freq_max=3.0)

# Optical modes only
optical = modes.filter_by_frequency(freq_min=3.0, freq_max=15.0)

# Specific range
specific = modes.filter_by_frequency(freq_min=5.0, freq_max=10.0)
```

## Troubleshooting

### File not found
Make sure the YAML file exists:
```python
from pathlib import Path

yaml_file = Path('phonopy_params.yaml')
if yaml_file.exists():
    structure, modes = load_from_phonopy_yaml(str(yaml_file))
else:
    print(f"File not found: {yaml_file}")
```

### Import errors
If you get import errors, ensure phononkit is installed:
```bash
python -c "import phononkit; print(phononkit.__version__)"
```

### Complex number warnings
ASE may warn about complex displacements. This is normal - the real part is used for visualization and is physically meaningful.

## Next Steps

1. Read the User Guide: `docs/user_guide/getting_started.md`
2. Check API documentation: `docs/api/`
3. Review methodology: `docs/methodology/`
4. Look at LLM docs: `LLMdocs/` (for AI/LLM integration)

## Support

- GitHub Issues: https://github.com/phonontools/phonon_kit/issues
- Documentation: See `docs/` directory
- Examples: You're looking at them!
