# API Reference

Import these entry points from `phononkit` unless noted otherwise. See
the [worked examples](../user_guide/examples.md) for executable workflows.

## Load and select modes

| API | Input and result |
|---|---|
| [`load_from_phonopy_yaml(path)`](../../phononkit/io/phonopy_loader.py) | Phonopy YAML plus the force constants or force data needed to build a dynamical matrix. Computes mesh modes and returns `(ase.Atoms, PhononModeCollection)`. |
| [`load_from_phbst(path)`](../../phononkit/io/phbst_loader.py) | ABINIT/anaddb `*_PHBST.nc`. Requires the `phbst` extra. Returns `(ase.Atoms, PhononModeCollection)` for the stored q-points, using the file's masses. Does not load separate directional Γ corrections or supply force constants. |
| [`PhononMode`](../../phononkit/modes/phonon_mode.py) | One band at a reduced reciprocal q-point. `frequency` is in THz; `eigenvector` is a complex vector of length `3 * n_atoms`, in atom-major Cartesian order. |
| [`PhononModeCollection`](../../phononkit/modes/mode_collection.py) | Index or iterate over modes. Use `filter_by_qpoint(qpoint)` or `filter_by_frequency(freq_min, freq_max)` to return a subset. |

Both loaders use the same eigenvector phase convention. The PHBST
conversion follows [Symphon](https://github.com/mailhexu/symphon/blob/main/symphon/io_phbst.py).
See [phonon conventions](../methodology/phonon_modes.md) for normalization.

## Generate, inspect, and export structures

| API | Input and result |
|---|---|
| [`generate_mode_displacement(mode, amplitude=1.0)`](../../phononkit/displacements/mode_displacement.py) | Returns a displaced ASE structure for one mode with the supplied amplitude parameter in Å. |
| [`generate_displaced_structure(structure, displacement)`](../../phononkit/displacements/mode_displacement.py) | Adds the Cartesian `(n_atoms, 3)` displacement array in Å to a copy of the input structure. |
| [`generate_thermal_displacement(modes, temperature=300.0, random_seed=None)`](../../phononkit/displacements/thermal_displacement.py) | Returns a Cartesian `(n_atoms, 3)` displacement array in Å. Temperature is in K; the result depends on the selected modes. |
| [`build_supercell(structure, supercell_matrix)`](../../phononkit/supercells/supercell_builder.py) | Constructs an ASE supercell from a 3×3 integer matrix. |
| [`save_mcif_file(modes, filename=...)`](../../phononkit/io/mcif.py) | Writes modulated CIF and returns the output path. Creates or replaces the output file. |

For lower-level tools, see the source modules for
[q-points](../../phononkit/qpoints/),
[projections](../../phononkit/projections/), and
[structural and symmetry analysis](../../phononkit/analysis/).
