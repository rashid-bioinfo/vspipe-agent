"""Configuration and safety limits for the virtual screening pipeline."""

import os
import shutil
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def _resolve_binary(env_var: str, default_name: str) -> str:
    """Resolve an external tool binary: env var > PATH > vendored ./bin fallback.

    Raising early with a clear message beats a cryptic FileNotFoundError deep
    inside a subprocess call once a request is already underway.
    """
    if override := os.environ.get(env_var):
        return override
    if found := shutil.which(default_name):
        return found
    vendored = PROJECT_ROOT / "bin" / default_name
    if vendored.exists():
        return str(vendored)
    raise RuntimeError(
        f"Could not find '{default_name}' on PATH, via ${env_var}, or at "
        f"{vendored}. See README.md for setup instructions."
    )


def vina_binary() -> str:
    return _resolve_binary("VINA_BINARY", "vina")


def obabel_binary() -> str:
    return _resolve_binary("OBABEL_BINARY", "obabel")


# Security / resource limits — deterministic gates before any expensive
# subprocess or LLM step runs, same role the $100 threshold played in the
# course's ambient-expense-agent.
MAX_LIGANDS_PER_REQUEST = 20
DOCKING_TIMEOUT_SECONDS = 120
PREP_TIMEOUT_SECONDS = 30
MAX_RECEPTOR_PDB_BYTES = (
    5_000_000  # 5 MB — a real protein structure is a few hundred KB
)

VINA_EXHAUSTIVENESS = 8
BOX_PADDING_ANGSTROM = 8.0

# Lipinski Rule of Five thresholds.
LIPINSKI_MAX_MOLECULAR_WEIGHT = 500.0
LIPINSKI_MAX_LOGP = 5.0
LIPINSKI_MAX_H_BOND_DONORS = 5
LIPINSKI_MAX_H_BOND_ACCEPTORS = 10
