import numpy as np
import pytest
from ase import Atoms

from phononkit.analysis import create_atom_mapping


def test_atom_mapping_uses_shortest_image_in_skew_cell():
    reference = Atoms("H", positions=[[0, 0, 0]], cell=[[2, 0, 0], [1.8, 1, 0], [0, 0, 2]], pbc=True)
    distorted = reference.copy()
    distorted.set_scaled_positions([[0.49, 0.49, 0]])

    _, distance = create_atom_mapping(reference, distorted, max_cost=1, warn_threshold=1)

    # The shortest image is one first lattice vector away, despite both fractions being below 0.5.
    assert distance == pytest.approx(np.hypot(0.138, 0.49))
