# `phononkit-project` command reference

Project a distorted supercell onto every phonon mode at every commensurate q-point in an ABINIT `*_PHBST.nc` file. The command and its NetCDF reader are included in the [standard installation](user_guide/installation.md).

## Usage

```text
phononkit-project PHBST --distorted PATH [--supercell-matrix M11 M12 M13 M21 M22 M23 M31 M32 M33] [--csv]
phononkit-project PHBST --demo [--csv]
phononkit-project --help
```

| Argument | Meaning |
| --- | --- |
| `PHBST` | ABINIT/anaddb phonon band structure file containing the reference primitive cell and modes. The command keeps only q-points that are both in the file and commensurate with the supercell. Partial coverage is allowed; if none match, the command exits with an error. No q-point selection is needed. |
| `--distorted PATH` | Distorted supercell in an ASE-readable format, for example Extended XYZ. The atom counts by element must match the reference supercell; the atoms need not be in the same order. |
| `--supercell-matrix` | Nine integers in row-major order. Diagonal and non-diagonal matrices are supported. With no matrix, the command infers it from the cell if the transform is close to integer. For a strained cell, supply the matrix of the **unstrained** reference supercell. |
| `--demo` | Generate a distorted 1×2×1 supercell from `PHBST` instead of reading a structure. |
| `--csv` | Write one CSV row per mode to standard output instead of the terminal tables. |

Use the same origin and cell basis for the reference and distorted structures. The command matches atoms by element and minimum periodic distance, so inspect ambiguous matches when atoms move far enough to change their nearest sites. The projection excludes homogeneous strain and rigid translation. Pure translational Γ modes have zero projection; finite-q acoustic modes are retained.

## Output

- **Terminal:** One table per q-point, labeled in reduced reciprocal coordinates. Each row gives the one-based mode index, frequency in cm⁻¹, and the real and imaginary parts of the projection in Å√amu. Frequencies and projection components are shown to four and six decimal places, respectively.
- **CSV:** Columns `qx,qy,qz`, `band` (one-based), `frequency_thz`, `Q_real_angstrom_sqrt_amu`, `Q_imag_angstrom_sqrt_amu`, and `weight_percent`. The percentage is the squared projection magnitude divided by the total squared mass-weighted internal displacement, times 100. With partial coverage, the percentages are not renormalized to sum to 100%. If no internal displacement remains above the 10⁻¹² Å tolerance, coefficients are zero and percentages are blank.
- **Diagnostics:** Standard error reports partial q-point coverage and, for nonzero internal displacement, the relative mass-weighted reconstruction residual using only the reported modes. Missing q-points can leave part of the displacement unreconstructed. The residual does not validate atom matching.

See the [projection formula and units](user_guide/examples.md#projection-formula-and-units) for the phase convention and the units of the squared projection.

## Try it

From the repository root, use the bundled PHBST file:

```bash
phononkit-project examples/phbst/LAO_PHBST.nc --demo
```

The command prints two tables (Γ and X), with 15 modes per table. See the [actual output](user_guide/examples.md#project-a-distortion-onto-all-commensurate-phbst-modes) or run it with [your own structure](user_guide/examples.md#use-your-own-distorted-structure), including a [strained supercell](user_guide/examples.md#strained-supercells).
