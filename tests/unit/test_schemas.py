"""Unit tests for input validation guardrails (screening/schemas.py)."""

import pytest
from pydantic import ValidationError

from screening.schemas import DockingBox, LigandInput, ScreeningRequest

VALID_BOX = DockingBox(
    center_x=1.0, center_y=1.0, center_z=1.0, size_x=20, size_y=20, size_z=20
)


def test_ligand_input_rejects_invalid_smiles() -> None:
    with pytest.raises(ValidationError):
        LigandInput(name="bad", smiles="this is not a molecule")


def test_ligand_input_accepts_valid_smiles() -> None:
    ligand = LigandInput(name="aspirin", smiles="CC(=O)OC1=CC=CC=C1C(=O)O")
    assert ligand.name == "aspirin"


def test_screening_request_requires_box_or_reference_ligand() -> None:
    with pytest.raises(ValidationError):
        ScreeningRequest(
            receptor_pdb="ATOM ...",
            ligands=[LigandInput(name="a", smiles="CCO")],
        )


def test_screening_request_accepts_explicit_box() -> None:
    request = ScreeningRequest(
        receptor_pdb="ATOM ...",
        ligands=[LigandInput(name="a", smiles="CCO")],
        docking_box=VALID_BOX,
    )
    assert request.docking_box == VALID_BOX


def test_screening_request_rejects_batch_over_the_cap() -> None:
    too_many = [LigandInput(name=f"l{i}", smiles="CCO") for i in range(21)]
    with pytest.raises(ValidationError, match="exceeds the per-request limit"):
        ScreeningRequest(
            receptor_pdb="ATOM ...",
            ligands=too_many,
            docking_box=VALID_BOX,
        )


def test_docking_box_rejects_oversized_dimensions() -> None:
    with pytest.raises(ValidationError):
        DockingBox(center_x=0, center_y=0, center_z=0, size_x=999, size_y=20, size_z=20)
