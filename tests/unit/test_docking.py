"""Unit tests for Vina output parsing and docking-box derivation.

No AutoDock Vina binary needed here — parse_best_affinity is tested against
a captured real Vina stdout sample, and derive_docking_box only reads the
real demo PDB text. The real-binary end-to-end run lives in
tests/integration/test_screening_pipeline.py.
"""

from pathlib import Path

import pytest

from screening.docking import derive_docking_box, parse_best_affinity

DEMO_PDB = Path(__file__).resolve().parent.parent.parent / "demo_data" / "1HSG.pdb"

# Captured from a real `vina` run against the 1HSG/aspirin demo case.
SAMPLE_VINA_STDOUT = """
mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1       -5.309          0          0
   2       -5.303      2.414      4.473
   3       -5.294      6.816      8.974
"""


def test_parse_best_affinity_extracts_mode_1() -> None:
    assert parse_best_affinity(SAMPLE_VINA_STDOUT) == -5.309


def test_parse_best_affinity_raises_on_unparseable_output() -> None:
    with pytest.raises(RuntimeError):
        parse_best_affinity("no docking results here")


def test_derive_docking_box_from_real_receptor() -> None:
    pdb_text = DEMO_PDB.read_text()

    box = derive_docking_box(pdb_text, "MK1")

    # Values independently computed from the real MK1 HETATM coordinates in
    # 1HSG.pdb — see demo_data/README.md.
    assert box.center_x == pytest.approx(13.07, abs=0.1)
    assert box.center_y == pytest.approx(22.47, abs=0.1)
    assert box.center_z == pytest.approx(5.56, abs=0.1)
    assert box.size_x > 0
    assert box.size_y > 0
    assert box.size_z > 0


def test_derive_docking_box_raises_for_unknown_resname() -> None:
    pdb_text = DEMO_PDB.read_text()

    with pytest.raises(ValueError, match="No HETATM records"):
        derive_docking_box(pdb_text, "ZZZ")
