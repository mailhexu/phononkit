import csv
import sys
from pathlib import Path

import numpy as np
import pytest
from ase.io import write

from phononkit import build_supercell, load_from_phbst
from phononkit.projections.cli import main


def test_partial_phbst_projects_only_stored_commensurate_modes(tmp_path, monkeypatch, capsys):
    phbst = Path(__file__).resolve().parents[2] / "examples" / "phbst" / "LAO_PHBST.nc"
    primitive, _ = load_from_phbst(phbst)
    distorted = build_supercell(primitive, np.diag([1, 4, 1]))
    # This cosine divides its squared weight equally between q_y = ±1/4.
    distorted.positions[::len(primitive), 0] += [0.02, 0, -0.02, 0]
    path = tmp_path / "distorted.extxyz"
    write(path, distorted)

    monkeypatch.setattr(sys, "argv", ["phononkit-project", str(phbst), "--distorted", str(path), "--csv"])
    main()
    stdout, stderr = capsys.readouterr()

    rows = list(csv.DictReader(stdout.splitlines()))
    qpoints = {(float(row["qx"]), float(row["qy"]), float(row["qz"])) for row in rows}
    assert qpoints == {(0, 0, 0), (0, 0.25, 0), (0, 0.5, 0)}
    assert sum(float(row["weight_percent"]) for row in rows) == pytest.approx(50, abs=1e-3)
    assert "3 of 4" in stderr
    residual = float(stderr.split("Relative mass-weighted reconstruction residual: ")[1].splitlines()[0])
    assert residual == pytest.approx(2**-0.5, abs=1e-3)
