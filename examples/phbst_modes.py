"""Print the phonon frequencies at the first stored q-point in a PHBST file."""

import argparse
from itertools import islice
from pathlib import Path

from phononkit import load_from_phbst


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phbst", type=Path, help="ABINIT/anaddb *_PHBST.nc file")
    args = parser.parse_args()

    structure, modes = load_from_phbst(args.phbst)
    print(f"{structure.get_chemical_formula()}: {len(structure)} atoms, {modes.n_modes} modes")
    qpoint = ", ".join(f"{coord:g}" for coord in modes[0].qpoint)
    print(f"First q-point (reduced coordinates): ({qpoint})")
    print("Band  Frequency (THz)")
    for band, mode in enumerate(islice(modes, 3 * len(structure)), start=1):
        print(f"{band:4d}  {mode.frequency:15.4f}")


if __name__ == "__main__":
    main()
