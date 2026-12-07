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

The full `projection.csv` output has 30 rows, with 15 bands at Γ and 15 at X:

```csv
qx,qy,qz,band,frequency_thz,Q_real_angstrom_sqrt_amu,Q_imag_angstrom_sqrt_amu,weight_percent
0.0,0.0,0.0,1,-2.4594547117749768,1.6054070641226687e-06,0.0,2.8989451667522073e-09
0.0,0.0,0.0,2,-2.459454711735966,3.2257956497391213e-06,0.0,1.1704243954560742e-08
0.0,0.0,0.0,3,-2.4594547116165164,0.08740904031524052,0.0,8.59374307633451
0.0,0.0,0.0,4,0.0,4.2680038651395234e-07,0.0,2.0488929573077493e-10
0.0,0.0,0.0,5,0.0,1.1894704911244664e-06,0.0,1.5913913980417258e-09
0.0,0.0,0.0,6,0.0,0.09821437289538544,0.0,10.849750655591082
0.0,0.0,0.0,7,6.430566445137935,-1.37062018240823e-18,0.0,2.113021454071661e-33
0.0,0.0,0.0,8,6.430566445156539,-5.0033916551753744e-18,0.0,2.8157796202475517e-32
0.0,0.0,0.0,9,6.430566445205917,4.62576159205832e-17,0.0,2.4067786660340046e-30
0.0,0.0,0.0,10,12.946795198691955,2.20628988718809e-08,0.0,5.475134725452191e-13
0.0,0.0,0.0,11,12.946795198706083,4.1935403240045163e-07,0.0,1.9780228690296426e-10
0.0,0.0,0.0,12,12.946795198735474,0.022226674132097463,0.0,0.5556721441552503
0.0,0.0,0.0,13,24.033369858820855,5.838542889263314e-09,0.0,3.834233975578347e-14
0.0,0.0,0.0,14,24.03336985883699,2.4744234059849047e-07,0.0,6.886803502903282e-11
0.0,0.0,0.0,15,24.03336985886135,0.0008611446700097032,0.0,0.0008341072524317813
0.0,0.5,0.0,1,-0.984915574934026,-6.574900931231542e-21,-9.312589243518556e-37,4.862370952587419e-38
0.0,0.5,0.0,2,-0.9849155749339447,0.2616447546520535,3.7058963371169284e-17,77.00053217750383
0.0,0.5,0.0,3,5.3125433061315395,3.828908123499594e-18,5.423206977301821e-34,1.6489958105345356e-32
0.0,0.5,0.0,4,5.312543306131542,5.006800931547458e-17,7.091556357615565e-33,2.819618233012169e-30
0.0,0.5,0.0,5,6.97118863270475,2.710341561807021e-19,3.838886386082413e-35,8.262618693436396e-35
0.0,0.5,0.0,6,8.913518610722447,-4.277370274770297e-16,-6.058401917838586e-32,2.0578956803729484e-28
0.0,0.5,0.0,7,9.06795208330393,4.321502975148939e-23,6.120910800501946e-39,2.1005803289908523e-42
0.0,0.5,0.0,8,9.06795208330393,0.05164012357718254,7.314228220146905e-18,2.99946782249614
0.0,0.5,0.0,9,11.41660356852387,-3.438677670547388e-17,-4.870490524739943e-33,1.330002932531573e-30
0.0,0.5,0.0,10,12.281912373211103,-1.6861760634190946e-17,-2.3882740188959567e-33,3.1979782172348786e-31
0.0,0.5,0.0,11,12.281912373211107,-3.6486660172106067e-17,-5.1679148112582565e-33,1.4974001941545482e-30
0.0,0.5,0.0,12,19.05772772166594,7.336407502848577e-18,1.0391175519096273e-33,6.053918279601726e-32
0.0,0.5,0.0,13,23.295589342949754,-2.2676461220269877e-19,-3.211859327611124e-35,5.783892662568365e-35
0.0,0.5,0.0,14,23.891127456612825,-3.2070034282337815e-18,-4.542350666887227e-34,1.1568272491296389e-32
0.0,0.5,0.0,15,23.891127456612843,1.0409333829264937e-17,1.4743621427075873e-33,1.2187525429325457e-31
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
