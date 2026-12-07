"""Project onto the commensurate phonon modes available in a PHBST file."""

import argparse
import csv
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from scipy.constants import c

from phononkit import build_supercell, load_from_phbst
from phononkit.analysis import create_atom_mapping


THZ_TO_CM_INV = 1e10 / c


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phbst", type=Path, help="ABINIT/anaddb *_PHBST.nc file")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--distorted", type=Path, help="Distorted supercell structure, in any atom order")
    source.add_argument("--demo", action="store_true", help="Generate the worked example's 1x2x1 distortion")
    parser.add_argument(
        "--supercell-matrix", type=int, nargs=9, metavar="N",
        help="Nine row-major entries of the unstrained reference matrix; required for strained input",
    )
    parser.add_argument("--csv", action="store_true", help="Write full-precision CSV instead of tables")
    args = parser.parse_args()
    if args.supercell_matrix is not None and args.distorted is None:
        parser.error("--supercell-matrix requires --distorted")

    primitive, modes = load_from_phbst(args.phbst)
    inverse_cell = np.linalg.inv(primitive.cell.array)
    distorted = None
    if args.demo:
        matrix = np.diag([1, 2, 1])
    else:
        distorted = read(args.distorted)
        if not np.isfinite(distorted.cell.array).all() or distorted.cell.volume == 0:
            parser.error("distorted structure must have a finite, nonsingular cell")
        if args.supercell_matrix is not None:
            matrix = np.array(args.supercell_matrix).reshape(3, 3)
        else:
            transform = distorted.cell.array @ inverse_cell
            matrix = np.rint(transform).astype(int)
            if not np.allclose(transform, matrix, atol=1e-6, rtol=0):
                parser.error("cannot infer an integer reference cell; specify --supercell-matrix")

    n_cells = round(abs(np.linalg.det(matrix)))
    if n_cells == 0:
        parser.error("supercell matrix is singular")
    if distorted is not None and len(distorted) != n_cells * len(primitive):
        parser.error("reference supercell matrix does not match the distorted structure's atom count")
    reference = build_supercell(primitive, matrix)
    if distorted is None:
        distorted = reference.copy()
        # Same basis atom in both cells: +0.01 Å uniform and ±0.02 Å alternating.
        distorted.positions[::len(primitive), 0] += [0.03, -0.01]
    if not np.array_equal(np.sort(distorted.numbers), np.sort(reference.numbers)):
        parser.error("distorted and reference structures must have the same chemical composition")

    bands_per_qpoint = 3 * len(primitive)
    blocks = {}
    for start in range(0, modes.n_modes, bands_per_qpoint):
        qpoint = modes[start].qpoint
        # ASE's supercell lattice is matrix @ primitive.cell; require matrix @ q to be integer.
        periodicity = matrix @ qpoint
        if np.allclose(periodicity, np.rint(periodicity), atol=1e-6, rtol=0):
            # The denominator of a commensurate q-point divides |det(matrix)|.
            key = tuple(np.rint(qpoint * n_cells).astype(int) % n_cells)
            blocks.setdefault(key, start)
    if not blocks:
        parser.error("PHBST contains no q-points commensurate with the reference supercell")
    if len(blocks) < n_cells:
        print(
            f"Warning: PHBST covers {len(blocks)} of {n_cells} commensurate q-points; "
            "projecting onto the available modes only.",
            file=sys.stderr,
        )

    # Preserve fractional coordinates to remove the homogeneous cell deformation.
    distorted.set_cell(reference.cell, scale_atoms=True, apply_constraint=False)
    with redirect_stdout(sys.stderr):
        mapping, _ = create_atom_mapping(reference, distorted, max_cost=0.5 * len(reference))
    # Unwrap atoms that crossed a periodic boundary, then form sqrt(m) * displacement.
    displacement, _ = find_mic(distorted.positions[mapping] - reference.positions, reference.cell)
    masses = reference.get_masses()
    # Remove rigid translation without suppressing finite-q acoustic distortions.
    displacement -= np.average(displacement, axis=0, weights=masses)
    if np.allclose(displacement, 0, atol=1e-12, rtol=0):
        print("No internal displacement above 1e-12 Å in the reference cell.", file=sys.stderr)
        displacement.fill(0)
    shape = (n_cells, len(primitive), 3)
    sqrt_masses = np.sqrt(masses)
    weighted = (sqrt_masses[:, None] * displacement).reshape(shape)
    reduced_positions = (reference.positions @ inverse_cell).reshape(shape)
    reconstruction = np.zeros(shape, dtype=complex)
    total_squared = np.vdot(weighted, weighted).real

    table = None
    if args.csv:
        table = csv.writer(sys.stdout, lineterminator="\n")
        table.writerow([
            "qx", "qy", "qz", "band", "frequency_thz",
            "Q_real_angstrom_sqrt_amu", "Q_imag_angstrom_sqrt_amu", "weight_percent",
        ])
    for q_index, start in enumerate(blocks.values()):
        qpoint = modes[start].qpoint
        bands = modes.modes[start:start + bands_per_qpoint]
        if total_squared:
            # PHBST eigenvectors use the Phonopy convention: phase at R + tau, not just R.
            phase = np.exp(2j * np.pi * (reduced_positions @ qpoint)) / np.sqrt(n_cells)
            q_displacement = np.einsum("ca,cad->ad", phase.conj(), weighted)
            eigenvectors = np.array([mode.eigenvector for mode in bands])
            coefficients = eigenvectors.conj() @ q_displacement.ravel()
            if np.allclose(qpoint, np.rint(qpoint), atol=1e-6, rtol=0):
                # Identify rigid Γ eigenvectors by their mass-weighted translation overlap.
                translation = sqrt_masses[:len(primitive)]
                translation = translation / np.linalg.norm(translation)
                overlap = np.einsum(
                    "bia,i->ba", eigenvectors.reshape(-1, len(primitive), 3),
                    translation * phase[0] * np.sqrt(n_cells),
                )
                acoustic = np.isclose(np.linalg.norm(overlap, axis=1), 1.0, atol=1e-8, rtol=0)
                coefficients[acoustic] = 0
            reconstruction += phase[:, :, None] * (coefficients @ eigenvectors).reshape(-1, 3)
        else:
            coefficients = np.zeros(len(bands), dtype=complex)

        if table is None:
            if q_index:
                print()
            coordinates = ", ".join(f"{coordinate:.6f}" for coordinate in qpoint)
            print(f"q = ({coordinates})  [reduced coordinates]")
            print(f"{'Index':>5}  {'Frequency (cm^-1)':>17}  {'Projection (Å√amu)':>23}")
            print(f"{'-' * 5}  {'-' * 17}  {'-' * 23}")
        for band, (mode, coefficient) in enumerate(zip(bands, coefficients), start=1):
            if table is None:
                frequency = mode.frequency * THZ_TO_CM_INV
                real = round(coefficient.real, 6) or 0.0
                imag = round(coefficient.imag, 6) or 0.0
                print(f"{band:5d}  {frequency:17.4f}  {real:11.6f} {imag:+10.6f}i")
            else:
                weight = 100 * abs(coefficient)**2 / total_squared if total_squared else ""
                table.writerow([*qpoint, band, mode.frequency, coefficient.real, coefficient.imag, weight])

    if total_squared:
        residual = np.linalg.norm(weighted - reconstruction) / np.sqrt(total_squared)
        print(f"Relative mass-weighted reconstruction residual: {residual:.2e}", file=sys.stderr)
