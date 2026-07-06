"""MCP server exposing the virtual screening pipeline as standalone tools.

Wraps the exact same functions the ADK Workflow calls (screening/chem.py,
prep.py, docking.py) — no duplicated pipeline logic — so the pipeline is
usable from any MCP-compatible client (Claude Desktop, Claude Code, etc.),
not just this one ADK agent.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

from mcp.server.fastmcp import FastMCP

from screening.chem import calculate_lipinski as _calculate_lipinski
from screening.chem import count_heavy_atoms
from screening.docking import derive_docking_box, run_vina
from screening.prep import prepare_ligand, prepare_receptor
from screening.schemas import LigandInput

mcp = FastMCP(
    name="vspipe-screening",
    instructions=(
        "Structure-based virtual screening tools: Lipinski Rule-of-Five "
        "drug-likeness filtering and real AutoDock Vina docking, adapted "
        "from the published VSpipe-GUI pipeline."
    ),
)


@mcp.tool()
def calculate_lipinski(name: str, smiles: str) -> dict:
    """Computes Lipinski Rule-of-Five descriptors for one compound.

    Args:
        name: A short identifier for the compound.
        smiles: The compound's SMILES string.

    Returns:
        Molecular weight, LogP, H-bond donor/acceptor counts, rotatable
        bonds, TPSA, and a list of any Rule-of-Five violations (empty list
        means fully compliant).
    """
    try:
        ligand = LigandInput(name=name, smiles=smiles)
    except ValueError as exc:
        return {"error": str(exc)}

    result = _calculate_lipinski(ligand)
    return {**result.model_dump(), "is_compliant": result.is_compliant}


@mcp.tool()
def dock_ligand(
    receptor_pdb: str,
    ligand_name: str,
    ligand_smiles: str,
    reference_ligand_resname: str,
) -> dict:
    """Docks one ligand into a receptor using real AutoDock Vina.

    The search box is derived from the receptor's own co-crystallized
    reference ligand coordinates (e.g. "MK1" for the 1HSG demo structure) —
    never guessed or hardcoded.

    Args:
        receptor_pdb: The full receptor PDB file text.
        ligand_name: A short identifier for the ligand.
        ligand_smiles: The ligand's SMILES string.
        reference_ligand_resname: HETATM residue name of the receptor's
            co-crystallized reference ligand, used to derive the docking box.

    Returns:
        The best-pose binding affinity (kcal/mol; more negative is a
        stronger predicted binder) and ligand efficiency (affinity per
        heavy atom).
    """
    try:
        ligand = LigandInput(name=ligand_name, smiles=ligand_smiles)
    except ValueError as exc:
        return {"error": str(exc)}

    try:
        box = derive_docking_box(receptor_pdb, reference_ligand_resname)
        with tempfile.TemporaryDirectory(prefix="vspipe-mcp-") as tmp:
            work_dir = Path(tmp)
            receptor_pdbqt = prepare_receptor(receptor_pdb, work_dir)
            ligand_pdbqt = prepare_ligand(ligand.smiles, ligand.name, work_dir)
            affinity = run_vina(receptor_pdbqt, ligand_pdbqt, box, work_dir)
    except (ValueError, RuntimeError) as exc:
        # Never fabricate a plausible-looking number on failure — surface
        # the real error (e.g. obabel/vina missing, or a bad reference
        # ligand residue name) instead.
        return {"error": str(exc)}

    heavy_atoms = count_heavy_atoms(ligand.smiles)
    return {
        "ligand_name": ligand.name,
        "best_affinity_kcal_mol": affinity,
        "num_heavy_atoms": heavy_atoms,
        "ligand_efficiency": -affinity / heavy_atoms if heavy_atoms else 0.0,
    }


if __name__ == "__main__":
    mcp.run()
