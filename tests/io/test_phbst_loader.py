import numpy as np
import pytest
from ase.units import Bohr

from phononkit import load_from_phbst


def test_load_phbst_preserves_masses_and_converts_non_gamma_mode(tmp_path):
    netcdf = pytest.importorskip("netCDF4")
    path = tmp_path / "sample_PHBST.nc"
    displacements = np.zeros((2, 6, 6, 2))
    displacements[..., 0] = np.eye(6)
    displacements[1, 0, 0] = [0, 1]
    displacements[1, 0, 3] = [1, 0]

    with netcdf.Dataset(path, "w") as dataset:
        for name, length in {"atom": 2, "species": 2, "q": 2, "xyz": 3,
                             "mode": 6, "complex": 2}.items():
            dataset.createDimension(name, length)
        for name, dtype, dims, data in [
            ("primitive_vectors", "f8", ("xyz", "xyz"), 8 * np.eye(3)),
            ("reduced_atom_positions", "f8", ("atom", "xyz"), [[0, 0, 0], [0.5, 0, 0]]),
            ("atomic_numbers", "f8", ("species",), [2, 1]),
            ("atom_species", "i4", ("atom",), [2, 1]),
            ("atomic_mass_units", "f8", ("species",), [4, 1]),
            ("qpoints", "f8", ("q", "xyz"), [[0, 0, 0], [0.5, 0, 0]]),
            ("phfreqs", "f8", ("q", "mode"), [[0] * 6, [-0.01, 0.02, 0, 0, 0, 0]]),
            ("phdispl_cart", "f8", ("q", "mode", "mode", "complex"), displacements),
        ]:
            dataset.createVariable(name, dtype, dims)[:] = data

    structure, modes = load_from_phbst(path)

    assert structure.get_chemical_symbols() == ["H", "He"]
    np.testing.assert_array_equal(structure.get_masses(), [1, 4])
    np.testing.assert_allclose(structure.cell, 8 * Bohr * np.eye(3))
    assert modes.n_modes == 12
    boundary_modes = modes.filter_by_qpoint(np.array([0.5, 0, 0]))
    mode = boundary_modes[0]
    assert mode.frequency == pytest.approx(-2.417989242)
    assert mode.gauge == "R"
    np.testing.assert_allclose(mode.eigenvector, np.array([1j, 0, 0, -2j, 0, 0]) / np.sqrt(5))
