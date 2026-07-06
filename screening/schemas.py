"""Pydantic schemas for the virtual screening pipeline.

Every external input (SMILES, PDB text, docking box) is validated here
before it reaches a subprocess or the filesystem — the "paved road" pattern
from the course: strict schemas instead of hand-parsed dicts/strings.
"""

from __future__ import annotations

from pydantic import BaseModel, Field, field_validator, model_validator
from rdkit import Chem

from screening.config import MAX_LIGANDS_PER_REQUEST, MAX_RECEPTOR_PDB_BYTES


class LigandInput(BaseModel):
    """A single compound to screen, identified by name and SMILES."""

    name: str = Field(min_length=1, max_length=100)
    smiles: str = Field(min_length=1, max_length=2000)

    @field_validator("smiles")
    @classmethod
    def smiles_must_be_a_valid_molecule(cls, value: str) -> str:
        if Chem.MolFromSmiles(value) is None:
            raise ValueError(f"'{value}' is not a parseable SMILES string.")
        return value


class DockingBox(BaseModel):
    """A Vina search box: a center point and per-axis size, in Angstroms."""

    center_x: float
    center_y: float
    center_z: float
    size_x: float = Field(gt=0, le=60)
    size_y: float = Field(gt=0, le=60)
    size_z: float = Field(gt=0, le=60)


class ScreeningRequest(BaseModel):
    """A request to screen one or more ligands against a receptor."""

    receptor_pdb: str = Field(min_length=1, max_length=MAX_RECEPTOR_PDB_BYTES)
    ligands: list[LigandInput] = Field(min_length=1)
    docking_box: DockingBox | None = None
    reference_ligand_resname: str | None = Field(default=None, max_length=10)
    strict_lipinski: bool = False

    @model_validator(mode="after")
    def enforce_batch_cap_and_box_source(self) -> ScreeningRequest:
        if len(self.ligands) > MAX_LIGANDS_PER_REQUEST:
            raise ValueError(
                f"Batch of {len(self.ligands)} ligands exceeds the "
                f"per-request limit of {MAX_LIGANDS_PER_REQUEST}."
            )
        if self.docking_box is None and not self.reference_ligand_resname:
            raise ValueError(
                "Provide either docking_box explicitly, or "
                "reference_ligand_resname to derive it from the receptor's "
                "own co-crystallized ligand."
            )
        return self


class LipinskiResult(BaseModel):
    """Lipinski Rule-of-Five descriptors and compliance for one ligand."""

    ligand_name: str
    molecular_weight: float
    logp: float
    h_bond_donors: int
    h_bond_acceptors: int
    rotatable_bonds: int
    tpsa: float
    violations: list[str] = Field(default_factory=list)

    @property
    def is_compliant(self) -> bool:
        return not self.violations


class DockingResult(BaseModel):
    """Result of docking one ligand into the receptor."""

    ligand_name: str
    best_affinity_kcal_mol: float
    num_heavy_atoms: int

    @property
    def ligand_efficiency(self) -> float:
        """Binding affinity normalized by size (kcal/mol per heavy atom).

        Mirrors VSpipe-GUI's existing ligand-efficiency metric — a smaller
        molecule with the same affinity is the more efficient binder.
        """
        if self.num_heavy_atoms == 0:
            return 0.0
        return -self.best_affinity_kcal_mol / self.num_heavy_atoms


class HitReport(BaseModel):
    """One ligand's combined Lipinski + docking outcome."""

    ligand_name: str
    lipinski: LipinskiResult
    docking: DockingResult | None = None
    skipped_docking_reason: str | None = None


class ScreeningReport(BaseModel):
    """The full ranked result set for a screening request."""

    hits: list[HitReport]
