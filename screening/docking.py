"""AutoDock Vina docking: search-box derivation, execution, and output parsing."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

from screening.config import (
    BOX_PADDING_ANGSTROM,
    DOCKING_TIMEOUT_SECONDS,
    VINA_EXHAUSTIVENESS,
    vina_binary,
)
from screening.schemas import DockingBox

_AFFINITY_ROW = re.compile(r"^\s*1\s+(-?\d+\.\d+)\s", re.MULTILINE)


def derive_docking_box(
    pdb_text: str, ligand_resname: str, padding: float = BOX_PADDING_ANGSTROM
) -> DockingBox:
    """Derives a Vina search box from a co-crystallized ligand's coordinates.

    Real virtual-screening practice: use the native ligand (if present) to
    define the pocket, rather than requiring the caller to already know
    binding-site coordinates. Reads HETATM records matching `ligand_resname`
    directly from the *original* (unfiltered) receptor PDB text — this must
    run before prep.clean_receptor_pdb strips those same HETATM lines.
    """
    xs, ys, zs = [], [], []
    for line in pdb_text.splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == ligand_resname:
            xs.append(float(line[30:38]))
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))

    if not xs:
        raise ValueError(
            f"No HETATM records found for ligand residue '{ligand_resname}' "
            "in the receptor PDB — cannot derive a docking box."
        )

    return DockingBox(
        center_x=sum(xs) / len(xs),
        center_y=sum(ys) / len(ys),
        center_z=sum(zs) / len(zs),
        size_x=(max(xs) - min(xs)) + padding,
        size_y=(max(ys) - min(ys)) + padding,
        size_z=(max(zs) - min(zs)) + padding,
    )


def run_vina(
    receptor_pdbqt: Path, ligand_pdbqt: Path, box: DockingBox, work_dir: Path
) -> float:
    """Runs a real AutoDock Vina docking and returns the best-pose affinity."""
    out_path = work_dir / f"{ligand_pdbqt.stem}_out.pdbqt"
    args = [
        vina_binary(),
        "--receptor",
        str(receptor_pdbqt),
        "--ligand",
        str(ligand_pdbqt),
        "--center_x",
        str(box.center_x),
        "--center_y",
        str(box.center_y),
        "--center_z",
        str(box.center_z),
        "--size_x",
        str(box.size_x),
        "--size_y",
        str(box.size_y),
        "--size_z",
        str(box.size_z),
        "--exhaustiveness",
        str(VINA_EXHAUSTIVENESS),
        "--out",
        str(out_path),
    ]
    try:
        result = subprocess.run(
            args,
            check=True,
            capture_output=True,
            text=True,
            timeout=DOCKING_TIMEOUT_SECONDS,
        )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"vina failed: {exc.stderr or exc.stdout}") from exc
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"vina timed out after {DOCKING_TIMEOUT_SECONDS}s") from exc

    return parse_best_affinity(result.stdout)


def parse_best_affinity(vina_stdout: str) -> float:
    """Extracts mode 1's binding affinity (kcal/mol) from Vina's stdout table."""
    match = _AFFINITY_ROW.search(vina_stdout)
    if not match:
        raise RuntimeError(
            f"Could not find a binding affinity in Vina output: {vina_stdout[-500:]!r}"
        )
    return float(match.group(1))
