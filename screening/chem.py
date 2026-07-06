"""RDKit-based cheminformatics: SMILES validation and Lipinski Rule of Five.

Deliberately cheap and dependency-light (pure RDKit, no subprocess, no
filesystem) so it can run as the first gate before the expensive docking
step — the deterministic-check-before-LLM/expensive-step pattern from the
course, applied here as deterministic-check-before-docking.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski

from screening.config import (
    LIPINSKI_MAX_H_BOND_ACCEPTORS,
    LIPINSKI_MAX_H_BOND_DONORS,
    LIPINSKI_MAX_LOGP,
    LIPINSKI_MAX_MOLECULAR_WEIGHT,
)
from screening.schemas import LigandInput, LipinskiResult


def calculate_lipinski(ligand: LigandInput) -> LipinskiResult:
    """Computes Lipinski Rule-of-Five descriptors for one ligand.

    Re-validates the SMILES independently of the Pydantic schema layer (this
    function may be called directly, e.g. from the MCP server, bypassing
    ScreeningRequest/LigandInput validation) rather than trusting the caller.
    """
    mol = Chem.MolFromSmiles(ligand.smiles)
    if mol is None:
        raise ValueError(f"'{ligand.smiles}' is not a parseable SMILES string.")

    molecular_weight = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    h_bond_donors = Lipinski.NumHDonors(mol)
    h_bond_acceptors = Lipinski.NumHAcceptors(mol)
    rotatable_bonds = Descriptors.NumRotatableBonds(mol)
    tpsa = Descriptors.TPSA(mol)

    violations: list[str] = []
    if molecular_weight > LIPINSKI_MAX_MOLECULAR_WEIGHT:
        violations.append(
            f"Molecular weight {molecular_weight:.1f} > {LIPINSKI_MAX_MOLECULAR_WEIGHT}"
        )
    if logp > LIPINSKI_MAX_LOGP:
        violations.append(f"LogP {logp:.2f} > {LIPINSKI_MAX_LOGP}")
    if h_bond_donors > LIPINSKI_MAX_H_BOND_DONORS:
        violations.append(
            f"H-bond donors {h_bond_donors} > {LIPINSKI_MAX_H_BOND_DONORS}"
        )
    if h_bond_acceptors > LIPINSKI_MAX_H_BOND_ACCEPTORS:
        violations.append(
            f"H-bond acceptors {h_bond_acceptors} > {LIPINSKI_MAX_H_BOND_ACCEPTORS}"
        )

    return LipinskiResult(
        ligand_name=ligand.name,
        molecular_weight=molecular_weight,
        logp=logp,
        h_bond_donors=h_bond_donors,
        h_bond_acceptors=h_bond_acceptors,
        rotatable_bonds=rotatable_bonds,
        tpsa=tpsa,
        violations=violations,
    )


def count_heavy_atoms(smiles: str) -> int:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"'{smiles}' is not a parseable SMILES string.")
    return mol.GetNumHeavyAtoms()
