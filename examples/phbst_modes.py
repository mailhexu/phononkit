"""Print the phonon frequencies at selected q-points in a PHBST file."""

import argparse
from pathlib import Path

import numpy as np

from phononkit import load_from_phbst
from phononkit.qpoints import find_nearest_qpoint


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phbst", type=Path, help="ABINIT/anaddb *_PHBST.nc file")
    parser.add_argument(
        "--q", type=float, nargs=3, action="append", metavar=("QX", "QY", "QZ"),
        help="Target in reduced coordinates; repeat for multiple targets (default: first stored q-point)",
    )
    args = parser.parse_args()
    if args.q is not None and not np.isfinite(args.q).all():
        parser.error("--q coordinates must be finite")

    structure, modes = load_from_phbst(args.phbst)
    if not modes:
        parser.error("PHBST file contains no q-points")
    bands_per_qpoint = 3 * len(structure)
    # Keep path order: collection.qpoints sorts and deduplicates the coordinates.
    stored_qpoints = np.array([
        modes[start].qpoint for start in range(0, modes.n_modes, bands_per_qpoint)
    ])
    targets = np.asarray(args.q) if args.q is not None else stored_qpoints[:1]

    print(
        f"{structure.get_chemical_formula()}: {len(structure)} atoms, {modes.n_modes} modes "
        f"(stored q-points: {len(stored_qpoints)})"
    )
    for target in targets:
        index, matched = find_nearest_qpoint(target, stored_qpoints)
        start = index * bands_per_qpoint
        requested = ", ".join(f"{coord:g}" for coord in target)
        qpoint = ", ".join(f"{coord:g}" for coord in matched)
        print(f"\nRequested q (reduced coordinates): ({requested})")
        print(f"q-point {index} (reduced coordinates): ({qpoint})")
        print("Band  Frequency (THz)")
        for band in range(bands_per_qpoint):
            print(f"{band + 1:4d}  {modes[start + band].frequency:15.4f}")


if __name__ == "__main__":
    main()
