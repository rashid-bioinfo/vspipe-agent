"""Integration tests for the MCP server (mcp_server/server.py).

Calls tools through the real MCP tool-manager interface (mcp.call_tool),
not the underlying Python functions directly, so these prove the MCP
wiring itself works, not just the pipeline logic (already covered
elsewhere). dock_ligand exercises a real AutoDock Vina run.
"""

import json
from pathlib import Path

import pytest

from mcp_server.server import mcp

DEMO_PDB = Path(__file__).resolve().parent.parent.parent / "demo_data" / "1HSG.pdb"


@pytest.mark.asyncio
async def test_lists_expected_tools() -> None:
    tools = await mcp.list_tools()
    names = {t.name for t in tools}
    assert names == {"calculate_lipinski", "dock_ligand"}


@pytest.mark.asyncio
async def test_calculate_lipinski_tool_call() -> None:
    result = await mcp.call_tool(
        "calculate_lipinski", {"name": "aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}
    )

    payload = json.loads(result[0].text)
    assert payload["is_compliant"] is True
    assert 175 < payload["molecular_weight"] < 185


@pytest.mark.asyncio
async def test_calculate_lipinski_tool_rejects_invalid_smiles() -> None:
    result = await mcp.call_tool(
        "calculate_lipinski", {"name": "bad", "smiles": "not a molecule"}
    )

    payload = json.loads(result[0].text)
    assert "error" in payload


@pytest.mark.asyncio
async def test_dock_ligand_tool_call_real_docking() -> None:
    result = await mcp.call_tool(
        "dock_ligand",
        {
            "receptor_pdb": DEMO_PDB.read_text(),
            "ligand_name": "aspirin",
            "ligand_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "reference_ligand_resname": "MK1",
        },
    )

    payload = json.loads(result[0].text)
    assert "error" not in payload
    assert -15.0 < payload["best_affinity_kcal_mol"] < -1.0
    assert payload["ligand_efficiency"] > 0


@pytest.mark.asyncio
async def test_dock_ligand_tool_surfaces_bad_reference_ligand_error() -> None:
    result = await mcp.call_tool(
        "dock_ligand",
        {
            "receptor_pdb": DEMO_PDB.read_text(),
            "ligand_name": "aspirin",
            "ligand_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "reference_ligand_resname": "ZZZ",
        },
    )

    payload = json.loads(result[0].text)
    assert "error" in payload
