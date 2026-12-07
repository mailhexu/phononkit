# Worked Examples

Run the commands from the PhononKit repository root after following the
[installation guide](installation.md). Install the `phbst` extra for the
ABINIT examples.

## 1. Analyze Phonopy modes

The [first analysis](getting_started.md#analyze-a-phonopy-calculation) uses
the bundled `examples/data/phonopy_params.yaml` to select modes, generate
displaced structures, and export an MCIF for visualization.

## 2. Check supercell commensurability

This example builds its own copper cell; it reads and writes no files.

```bash
python examples/supercell_analysis.py
```

```text
Supercell has 8 atoms
  q = [0.5 0.  0. ]: Commensurate
  q = [0.3 0.  0. ]: Incommensurate
```

The wave at `q = (0.5, 0, 0)` in reduced reciprocal coordinates fits
the 2×2×2 supercell; `q = (0.3, 0, 0)` does not.

## 3. ABINIT PHBST Modes (`phbst_modes.py`)

Print the frequencies, in THz, at selected q-points in a PHBST file.
Use `curl` to obtain the sample PHBST files. The script prints results
without writing any output files.

### Single q-point: 1T-MoS₂

Without `--q`, the script prints the first stored q-point. Symphon's
1T-MoS₂ sample contains only Γ.

```bash
sample_dir=$(mktemp -d)
curl -fsSL -o "$sample_dir/run_PHBST.nc" \
  https://raw.githubusercontent.com/mailhexu/symphon/26605e2b7e0a62ba0a2317ca63163e900d7db002/examples/1_basic_anaddb/MoS2_1T/run_PHBST.nc
python examples/phbst_modes.py "$sample_dir/run_PHBST.nc"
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

### Multiple q-points: Symphon band path

Pass `--q QX QY QZ` once per target in reduced reciprocal coordinates. The
script finds the closest stored q-point by Euclidean distance in those
coordinates, without wrapping or interpolation. Ties select the first
occurrence in the file.

```bash
sample_dir=$(mktemp -d)
curl -fsSL -o "$sample_dir/LAO_PHBST.nc" \
  https://raw.githubusercontent.com/mailhexu/symphon/26605e2b7e0a62ba0a2317ca63163e900d7db002/examples/4_multi_kpoint_anaddb/LAO_PHBST.nc
python examples/phbst_modes.py "$sample_dir/LAO_PHBST.nc" \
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

## 4. Project a Distortion onto All Commensurate PHBST Modes

Use the `LAO_PHBST.nc` downloaded in the [multi-q example above](#multiple-q-points-symphon-band-path):

```bash
python examples/phbst_project_distortion.py "$sample_dir/LAO_PHBST.nc" > projection.csv
```

The script makes a 1×2×1 supercell and shifts the same basis atom by
`+0.03 Å` and `−0.01 Å` in the two cells. It projects the difference
between the distorted and reference structures without receiving any
q-point coordinates or indices. The uniform and alternating components
have amplitudes of `0.01 Å` and `0.02 Å`, so their squared weights are 20%
at Γ and 80% at X.

`projection.csv` has 30 rows: 15 bands at each of Γ and X, including
modes with zero projection. Its first row is:

```csv
qx,qy,qz,band,frequency_thz,Q_real_angstrom_sqrt_amu,Q_imag_angstrom_sqrt_amu,weight_percent
0.0,0.0,0.0,1,-2.4594547117749768,1.6054070641226687e-06,0.0,2.8989451667522073e-09
```

Coordinates are reduced reciprocal coordinates, and band numbering starts
at 1 within each q-point. `Q` is the complex mass-weighted coefficient in
Å√amu. `weight_percent` is 100 × |Q|² divided by the squared mass-weighted
norm of the entire distortion; summing it by q-point recovers 20% at Γ
and 80% at X. If there is no internal displacement, all coefficients are
zero and the weights are blank because the denominator is zero. Warnings
and the reconstruction residual go to stderr, not into the CSV.

To read your own distorted structure instead:

```bash
python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted distorted.extxyz > projection.csv
```

For an unstrained cell, the script infers the integer supercell matrix.
Atoms may be in any order: it matches each reference atom to one distorted
atom of the same element by minimizing the total periodic distance. Use
structures with the same composition and origin; large displacements that
exchange equivalent sites can make the correspondence ambiguous.

### Strained supercells

Give the integer matrix of the reference supercell **before applying strain**.
Pass its nine entries in row-major order. For example, for the non-diagonal
reference matrix `[[1, 0, 0], [1, 2, 0], [0, 0, 1]]`:

```bash
python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted strained.extxyz --supercell-matrix 1 0 0 1 2 0 0 0 1 > projection.csv
```

The script maps the distorted fractional coordinates into the reference
cell before matching atoms. This removes homogeneous stretch and shear
from the projection. The coefficients describe the remaining internal
distortion in the PHBST reference basis, not modes recalculated at strain.

The PHBST must explicitly contain one full band set per q-point commensurate
with the reference matrix, modulo reciprocal lattice vectors. The band-path
sample covers 1×2×1 but lacks a required q-point for 2×2×1.
