"""Receptor and ligand preparation via Open Babel.

Mirrors VSpipe-GUI's own receptor-preparation and ligand-preparation stages,
using Open Babel instead of MGLTools for a lighter dependency footprint.

All subprocess calls use fixed argument lists (never shell=True) and only
ever write inside a caller-provided, per-request temp directory — never a
caller-supplied path — so a crafted ligand name or SMILES can't be used for
command injection or path traversal.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from screening.config import PREP_TIMEOUT_SECONDS, obabel_binary


def _run_obabel(args: list[str]) -> None:
    try:
        subprocess.run(
            [obabel_binary(), *args],
            check=True,
            capture_output=True,
            text=True,
            timeout=PREP_TIMEOUT_SECONDS,
        )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"obabel failed: {exc.stderr or exc.stdout}") from exc
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"obabel timed out after {PREP_TIMEOUT_SECONDS}s") from exc


def clean_receptor_pdb(pdb_text: str) -> str:
    """Strips HETATM records (waters, co-crystallized ligands) from a PDB.

    Docking needs a protein-only rigid receptor — an un-stripped receptor
    would include the native ligand and water molecules as part of the
    "rigid" structure, occluding the very binding site being docked into.
    """
    kept_lines = [
        line
        for line in pdb_text.splitlines()
        if line.startswith("ATOM") or line.startswith("TER")
    ]
    kept_lines.append("END")
    return "\n".join(kept_lines) + "\n"


def prepare_receptor(pdb_text: str, work_dir: Path) -> Path:
    """Cleans a receptor PDB and converts it to a rigid-receptor PDBQT."""
    pdb_path = work_dir / "receptor.pdb"
    pdb_path.write_text(clean_receptor_pdb(pdb_text))

    pdbqt_path = work_dir / "receptor.pdbqt"
    _run_obabel([str(pdb_path), "-O", str(pdbqt_path), "-xr"])
    return pdbqt_path


def prepare_ligand(smiles: str, ligand_name: str, work_dir: Path) -> Path:
    """Generates 3D coordinates for a SMILES string and converts to PDBQT."""
    safe_name = "".join(c if c.isalnum() else "_" for c in ligand_name) or "ligand"
    pdbqt_path = work_dir / f"{safe_name}.pdbqt"
    _run_obabel(["-:" + smiles, "-O", str(pdbqt_path), "--gen3d"])
    return pdbqt_path
