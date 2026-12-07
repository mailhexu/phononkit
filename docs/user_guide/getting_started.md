# Getting Started

[Install Phonon Kit](installation.md), then start Python from the repository
root. The first example uses a bundled Phonopy calculation and writes no files.

## Analyze a Phonopy calculation

The bundled `examples/data/phonopy_params.yaml` describes BaTiO₃. The
loader uses Phonopy to compute a mesh of modes. Select Γ (the origin
in reduced reciprocal coordinates) to inspect one set of bands.

```python
import numpy as np
from phononkit import load_from_phonopy_yaml

structure, modes = load_from_phonopy_yaml("examples/data/phonopy_params.yaml")
gamma = modes.filter_by_qpoint(np.zeros(3))
stable = gamma.filter_by_frequency(freq_min=0.1)
print(f"{structure.get_chemical_formula()}: {gamma.n_modes} Γ modes")
print(f"Lowest Γ frequency: {gamma.frequencies.min():.4f} THz")
print(f"Γ modes at or above 0.1 THz: {stable.n_modes}")
```

```text
BaO3Ti: 15 Γ modes
Lowest Γ frequency: -6.0487 THz
Γ modes at or above 0.1 THz: 9
```

Negative frequencies represent imaginary modes, not acoustic modes. The
`0.1 THz` cutoff is for this example: it excludes the imaginary and
near-zero modes before generating displacements.

## Generate and inspect atomic displacements

Continue in the same Python session. This writes a single-mode distortion
(`displaced.vasp`), a 300 K displacement pattern using only the selected Γ
modes (`thermal.vasp`), and the selected mode patterns (`stable_gamma.mcif`).
The Γ-only thermal pattern illustrates the API; it is not a full-mesh
thermal calculation.

```python
from ase.io import write
from phononkit import (
    generate_displaced_structure,
    generate_mode_displacement,
    generate_thermal_displacement,
)
from phononkit.io import save_mcif_file

write("displaced.vasp", generate_mode_displacement(stable[0], amplitude=0.1))
thermal = generate_thermal_displacement(stable, temperature=300, random_seed=42)
write("thermal.vasp", generate_displaced_structure(structure, thermal))
save_mcif_file(stable, filename="stable_gamma.mcif")
```

Both VASP files contain five atoms: `displaced.vasp` shows a single mode,
whereas `thermal.vasp` combines the selected modes. View them in
[VESTA](https://jp-minerals.org/vesta/) or with `ase gui displaced.vasp`.
Open `stable_gamma.mcif` in a viewer that supports modulated CIF, such as VESTA.

## Use your own phonon data

- **Phonopy:** Replace the sample path with a Phonopy YAML file and the
  force constants or force data needed to build its dynamical matrix. A
  structure-only YAML is not enough. Choose q-points and frequency bounds
  appropriate to your calculation.
- **ABINIT:** Install the [`phbst` extra](installation.md) and pass a PHBST
  NetCDF file from `anaddb`. The loader uses the stored q-points and masses;
  it does not interpolate, load separate directional Γ corrections, or
  provide a force-constant model.

### Loading ABINIT phonon bands

In Python, pass your own `run_PHBST.nc` or download the MoS₂ sample from
the [PHBST worked example](examples.md#3-abinit-phbst-modes-phbst_modespy).
Replace `run_PHBST.nc` with its path if you downloaded it elsewhere.

```python
from phononkit import load_from_phbst

structure, modes = load_from_phbst("run_PHBST.nc")
print(structure.get_chemical_formula(), modes.n_modes)
```

For the MoS₂ sample this prints `MoS2 9`. Frequencies are in THz.

### Projecting a strained supercell

Run this from the repository root with the `phbst` extra installed. Supply
`modes_PHBST.nc` for the unstrained reference and `strained.extxyz` for
the distorted supercell:

```bash
python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted strained.extxyz --supercell-matrix 1 0 0 1 2 0 0 0 1 > projection.csv
```

The nine numbers are example entries in row-major order for the
**unstrained** supercell matrix. The script removes homogeneous strain,
then writes one CSV row per mode at every commensurate q-point, with its
complex coefficient (Å√amu) and weight. The PHBST file must contain all
those q-points. See the
[distortion projection example](examples.md#4-project-a-distortion-onto-all-commensurate-phbst-modes)
for a runnable sample and how to interpret the output.

See the [API reference](../api/index.md) for units and public entry points,
or the [phonon conventions](../methodology/phonon_modes.md) for normalization.
