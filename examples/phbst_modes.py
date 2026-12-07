"""Print the phonon frequencies at selected q-points in a PHBST file."""

import argparse
from pathlib import Path

from phononkit import load_from_phbst


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phbst", type=Path, help="ABINIT/anaddb *_PHBST.nc file")
    parser.add_argument(
        "--q-index", type=int, nargs="+", default=[0],
        help="Zero-based q-point indices in file order (default: 0)",
    )
    args = parser.parse_args()

    structure, modes = load_from_phbst(args.phbst)
    bands_per_qpoint = 3 * len(structure)
    n_qpoints = modes.n_modes // bands_per_qpoint
    for index in args.q_index:
        if not 0 <= index < n_qpoints:
            parser.error(f"q-point index {index} out of range; file stores {n_qpoints} q-points")

    print(
        f"{structure.get_chemical_formula()}: {len(structure)} atoms, {modes.n_modes} modes "
        f"(stored q-points: {n_qpoints})"
    )
    for index in args.q_index:
        start = index * bands_per_qpoint
        qpoint = ", ".join(f"{coord:g}" for coord in modes[start].qpoint)
        print(f"\nq-point {index} (reduced coordinates): ({qpoint})")
        print("Band  Frequency (THz)")
        for band in range(bands_per_qpoint):
            print(f"{band + 1:4d}  {modes[start + band].frequency:15.4f}")


if __name__ == "__main__":
    main()
