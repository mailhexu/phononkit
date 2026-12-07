"""Load phonon modes from ABINIT/anaddb PHBST NetCDF files."""

from pathlib import Path
from typing import Tuple, Union

import numpy as np
from ase import Atoms, units

from phononkit.modes.mode_collection import PhononModeCollection
from phononkit.modes.phonon_mode import PhononMode


def load_from_phbst(path: Union[str, Path]) -> Tuple[Atoms, PhononModeCollection]:
    """Return the structure and modes at the q-points stored in a PHBST file.

    Frequencies are in THz. Eigenvectors are unit-normalized, mass-weighted,
    and use the same gauge as the Phonopy YAML loader. Requires the ``phbst``
    extra. Direction-dependent Γ corrections stored separately are not read.
    """
    try:
        from netCDF4 import Dataset
    except ImportError as exc:
        raise ImportError("PHBST support requires `pip install 'phononkit[phbst]'`.") from exc

    modes = []
    with Dataset(path) as dataset:

        def read_array(name: str, index: Union[int, slice] = slice(None)) -> np.ndarray:
            data = dataset.variables[name][index]
            if np.ma.is_masked(data) or not np.isfinite(np.asarray(data)).all():
                raise ValueError(f"Invalid or missing values in PHBST variable {name!r}")
            return np.asarray(data)

        required = {
            "primitive_vectors", "reduced_atom_positions", "atomic_numbers",
            "atom_species", "atomic_mass_units", "qpoints", "phfreqs", "phdispl_cart",
        }
        if missing := required - dataset.variables.keys():
            raise ValueError(f"Missing PHBST variables: {', '.join(sorted(missing))}")

        positions = read_array("reduced_atom_positions")
        cell = read_array("primitive_vectors") * units.Bohr
        numbers = read_array("atomic_numbers")
        species = read_array("atom_species") - 1
        species_masses = read_array("atomic_mass_units")
        if species_masses.shape != numbers.shape or np.any(species_masses <= 0):
            raise ValueError("Invalid atomic masses in PHBST file")
        if np.any(species < 0) or np.any(species >= len(numbers)):
            raise ValueError("Invalid atom_species indices in PHBST file")
        masses = species_masses[species]
        structure = Atoms(
            numbers=numbers[species].astype(int), masses=masses,
            scaled_positions=positions, cell=cell, pbc=True,
        )

        qpoints = read_array("qpoints")
        frequencies = read_array("phfreqs") / (units.J * units._hplanck * 1e12)
        n_modes = 3 * len(structure)
        mode_shape = (len(qpoints), n_modes)
        if (
            qpoints.shape != (len(qpoints), 3)
            or frequencies.shape != mode_shape
            or dataset.variables["phdispl_cart"].shape != (*mode_shape, n_modes, 2)
        ):
            raise ValueError("Inconsistent q-point or mode dimensions in PHBST file")

        sqrt_masses = np.sqrt(masses)
        for iq, qpoint in enumerate(qpoints):
            raw = read_array("phdispl_cart", iq)
            eigenvectors = raw[..., 0] + 1j * raw[..., 1]
            # Symphon's PHBST → Phonopy conversion removes the basis-position phase.
            factors = sqrt_masses * np.exp(-2j * np.pi * (positions @ qpoint))
            eigenvectors *= factors.repeat(3)
            norms = np.linalg.norm(eigenvectors, axis=1)
            if np.any(norms == 0):
                raise ValueError(f"Zero displacement vector at PHBST q-point index {iq}")
            eigenvectors /= norms[:, None]
            modes.extend(
                PhononMode(frequency, eigenvector, qpoint, structure, masses, gauge="R")
                for frequency, eigenvector in zip(frequencies[iq], eigenvectors)
            )

    return structure, PhononModeCollection(modes)
