"""Unit tests for Lipinski Rule-of-Five calculation (screening/chem.py)."""

import pytest

from screening.chem import calculate_lipinski, count_heavy_atoms
from screening.schemas import LigandInput

ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"
# Real drug known to violate Lipinski on molecular weight (613.8 > 500) —
# used as the deliberate violator in the demo dataset too.
INDINAVIR_SMILES = (
    "CC(C)(C)NC(=O)C1CN(CCN1CC(CC(CC2=CC=CC=C2)C(=O)NC3C(CC4=CC=CC=C34)O)O)CC5=CN=CC=C5"
)


def test_aspirin_is_lipinski_compliant() -> None:
    result = calculate_lipinski(LigandInput(name="aspirin", smiles=ASPIRIN_SMILES))

    assert result.violations == []
    assert result.is_compliant
    assert 175 < result.molecular_weight < 185
    assert result.h_bond_donors == 1
    assert result.h_bond_acceptors == 3


def test_indinavir_violates_molecular_weight() -> None:
    result = calculate_lipinski(LigandInput(name="indinavir", smiles=INDINAVIR_SMILES))

    assert not result.is_compliant
    assert any("Molecular weight" in v for v in result.violations)
    assert result.molecular_weight > 500


def test_calculate_lipinski_rejects_invalid_smiles_even_bypassing_schema() -> None:
    # LigandInput's own validator would normally catch this; calculate_lipinski
    # re-validates independently since it may be called directly (e.g. from
    # an MCP server) without going through ScreeningRequest/LigandInput first.
    forged = LigandInput.model_construct(name="bad", smiles="not_a_smiles!!!")
    with pytest.raises(ValueError):
        calculate_lipinski(forged)


def test_count_heavy_atoms() -> None:
    assert count_heavy_atoms(ASPIRIN_SMILES) == 13
