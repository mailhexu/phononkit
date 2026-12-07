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
python examples/phbst_project_distortion.py "$sample_dir/LAO_PHBST.nc"
```

The script makes a 1×2×1 supercell and shifts the same basis atom by
`+0.03 Å` and `−0.01 Å` in the two cells. It projects the difference
between the distorted and reference structures without receiving any
q-point coordinates or indices. The uniform and alternating components
have amplitudes of `0.01 Å` and `0.02 Å`, so their squared weights are 20%
at Γ and 80% at X.

The terminal shows a separate table of 15 modes at each q-point:

```text
q = (0.000000, 0.000000, 0.000000)  [reduced coordinates]
Index  Frequency (cm^-1)       Projection (Å√amu)
-----  -----------------  -----------------------
    1           -82.0386     0.000002  +0.000000i
    2           -82.0386     0.000003  +0.000000i
    3           -82.0386     0.087409  +0.000000i
    4             0.0000     0.000000  +0.000000i
    5             0.0000     0.000001  +0.000000i
    6             0.0000     0.098214  +0.000000i
    7           214.5006     0.000000  +0.000000i
    8           214.5006     0.000000  +0.000000i
    9           214.5006     0.000000  +0.000000i
   10           431.8586     0.000000  +0.000000i
   11           431.8586     0.000000  +0.000000i
   12           431.8586     0.022227  +0.000000i
   13           801.6669     0.000000  +0.000000i
   14           801.6669     0.000000  +0.000000i
   15           801.6669     0.000861  +0.000000i

q = (0.000000, 0.500000, 0.000000)  [reduced coordinates]
Index  Frequency (cm^-1)       Projection (Å√amu)
-----  -----------------  -----------------------
    1           -32.8532     0.000000  +0.000000i
    2           -32.8532     0.261645  +0.000000i
    3           177.2074     0.000000  +0.000000i
    4           177.2074     0.000000  +0.000000i
    5           232.5338     0.000000  +0.000000i
    6           297.3230     0.000000  +0.000000i
    7           302.4743     0.000000  +0.000000i
    8           302.4743     0.051640  +0.000000i
    9           380.8169     0.000000  +0.000000i
   10           409.6805     0.000000  +0.000000i
   11           409.6805     0.000000  +0.000000i
   12           635.6974     0.000000  +0.000000i
   13           777.0572     0.000000  +0.000000i
   14           796.9222     0.000000  +0.000000i
   15           796.9222     0.000000  +0.000000i
```

The index starts at 1 within each q-point. Small coefficients can round
to zero on screen. For an unrounded table with frequencies in THz, use `--csv`:

```bash
python examples/phbst_project_distortion.py "$sample_dir/LAO_PHBST.nc" --csv > projection.csv
```

### Projection formula and units

Let $N$ be the number of primitive cells in the supercell. For atom $i$
in cell $\ell$, let $m_i$ be its mass in amu, $\mathbf{s}_{\ell i}$
its reference position in reduced primitive-cell coordinates, and
$\Delta u_{\ell i\alpha}$ its Cartesian displacement in Å along
direction $\alpha$, after atom matching and removal of homogeneous
strain. For band $\nu$ at reduced reciprocal q-point $\mathbf q$,
the projection onto the unit-normalized PHBST eigenvector $e$ is

$$
Q_{\mathbf q\nu} =
\frac{1}{\sqrt N}
\sum_{\ell,i,\alpha} e_{i\alpha,\nu}^{*}(\mathbf q)
\,\exp\!\left(-2\pi\mathrm{i}\,\mathbf q\cdot\mathbf s_{\ell i}\right)
\,\sqrt{m_i}\,\Delta u_{\ell i\alpha}.
$$

The asterisk denotes complex conjugation. $Q_{\mathbf q\nu}$ is a
complex coefficient in **Å√amu**. The squared projection is the
squared magnitude, not the complex square:

$$
|Q_{\mathbf q\nu}|^2
= (\operatorname{Re} Q_{\mathbf q\nu})^2 + (\operatorname{Im} Q_{\mathbf q\nu})^2
\qquad [\mathrm{Å^2\,amu}].
$$

The CSV column `weight_percent` reports this quantity as a percentage of
the total squared mass-weighted displacement:

$$
100\,\frac{|Q_{\mathbf q\nu}|^2}
{\displaystyle\sum_{\ell,i,\alpha}m_i\,|\Delta u_{\ell i\alpha}|^2}.
$$

For example, mode 2 at X has $Q \approx 0.261645 + 0\,\mathrm{i}$ Å√amu,
so its squared projection is approximately **0.068458 Å² amu** and its
weight is **77.00%** of the whole distortion. If the internal displacement
is zero, all coefficients are zero and the CSV leaves weights blank.
Warnings and the reconstruction residual go to stderr in either format.

### Use your own distorted structure

```bash
python examples/phbst_project_distortion.py modes_PHBST.nc \
  --distorted distorted.extxyz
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
  --distorted strained.extxyz --supercell-matrix 1 0 0 1 2 0 0 0 1
```

The script maps the distorted fractional coordinates into the reference
cell before matching atoms. This removes homogeneous stretch and shear
from the projection. The coefficients describe the remaining internal
distortion in the PHBST reference basis, not modes recalculated at strain.

The PHBST must explicitly contain one full band set per q-point commensurate
with the reference matrix, modulo reciprocal lattice vectors. The band-path
sample covers 1×2×1 but lacks a required q-point for 2×2×1.
