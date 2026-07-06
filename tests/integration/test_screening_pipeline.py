"""Real end-to-end integration test: actual Open Babel + AutoDock Vina runs.

Requires `obabel` and `vina` to be installed/resolvable (see README.md).
Uses the small, fast, real demo case (1HSG + aspirin) rather than a full
compound library, so this stays fast enough for routine test runs.
"""

import tempfile
from pathlib import Path

from screening.chem import calculate_lipinski, count_heavy_atoms
from screening.docking import derive_docking_box, run_vina
from screening.prep import prepare_ligand, prepare_receptor
from screening.schemas import LigandInput

DEMO_PDB = Path(__file__).resolve().parent.parent.parent / "demo_data" / "1HSG.pdb"
ASPIRIN = LigandInput(name="aspirin", smiles="CC(=O)OC1=CC=CC=C1C(=O)O")


def test_real_docking_run_against_1hsg() -> None:
    pdb_text = DEMO_PDB.read_text()
    box = derive_docking_box(pdb_text, "MK1")
    lipinski = calculate_lipinski(ASPIRIN)
    assert lipinski.is_compliant  # aspirin is a known Lipinski-compliant drug

    with tempfile.TemporaryDirectory(prefix="vspipe-test-") as tmp:
        work_dir = Path(tmp)
        receptor_pdbqt = prepare_receptor(pdb_text, work_dir)
        assert receptor_pdbqt.exists()
        assert receptor_pdbqt.stat().st_size > 0

        ligand_pdbqt = prepare_ligand(ASPIRIN.smiles, ASPIRIN.name, work_dir)
        assert ligand_pdbqt.exists()

        affinity = run_vina(receptor_pdbqt, ligand_pdbqt, box, work_dir)

    # A real docking affinity for a small molecule in a real protein pocket
    # is a moderately negative number — not zero, not an absurd outlier.
    # This is a plausibility check, not a pinned exact value (Vina's
    # stochastic search can vary slightly run to run).
    assert -15.0 < affinity < -1.0

    heavy_atoms = count_heavy_atoms(ASPIRIN.smiles)
    ligand_efficiency = -affinity / heavy_atoms
    assert ligand_efficiency > 0
