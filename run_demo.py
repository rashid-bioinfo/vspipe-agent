"""Terminal demo: screens indinavir, aspirin, and ibuprofen against 1HSG.

Run with: uv run python run_demo.py

Prints a clean, readable summary followed by the agent's full natural-
language recommendation — intended as a recording-friendly alternative to
pasting a large PDB payload into the playground chat UI.
"""

import json
from pathlib import Path

from dotenv import load_dotenv

load_dotenv()

from google.adk.runners import InMemoryRunner  # noqa: E402
from google.genai import types  # noqa: E402

from app.agent import root_agent  # noqa: E402

DEMO_PDB = Path(__file__).parent / "demo_data" / "1HSG.pdb"

LIGANDS = [
    {
        "name": "indinavir",
        "smiles": "CC(C)(C)NC(=O)C1CN(CCN1CC(CC(CC2=CC=CC=C2)C(=O)NC3C(CC4=CC=CC=C34)O)O)CC5=CN=CC=C5",
    },
    {"name": "aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
    {"name": "ibuprofen", "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"},
]


def main() -> None:
    payload = {
        "receptor_pdb": DEMO_PDB.read_text(),
        "ligands": LIGANDS,
        "reference_ligand_resname": "MK1",
    }

    print("=" * 64)
    print("  VSpipe-Agent — Virtual Screening Demo")
    print("  Receptor: 1HSG (HIV-1 protease, RCSB PDB)")
    print(
        f"  Screening {len(LIGANDS)} compounds: "
        f"{', '.join(ligand['name'] for ligand in LIGANDS)}"
    )
    print("=" * 64)
    print()
    print("Running real Lipinski filtering (RDKit) + real docking (AutoDock Vina)...\n")

    runner = InMemoryRunner(agent=root_agent, app_name="demo")
    session = runner.session_service.create_session_sync(
        user_id="demo_user", app_name="demo"
    )
    message = types.Content(
        role="user", parts=[types.Part.from_text(text=json.dumps(payload))]
    )

    screening_report = None
    final_text = None
    for event in runner.run(
        user_id="demo_user", session_id=session.id, new_message=message
    ):
        if event.actions and event.actions.state_delta.get("screening_report"):
            screening_report = event.actions.state_delta["screening_report"]
        if event.content and event.content.parts:
            for part in event.content.parts:
                if part.text:
                    final_text = part.text

    if screening_report:
        print(f"{'Compound':<12} {'Affinity':>14}   Lipinski")
        print("-" * 50)
        for hit in screening_report["hits"]:
            docking = hit.get("docking")
            affinity = (
                f"{docking['best_affinity_kcal_mol']:.2f} kcal/mol"
                if docking
                else "skipped"
            )
            violations = hit["lipinski"]["violations"]
            status = "PASS" if not violations else f"FAIL — {violations[0]}"
            print(f"{hit['ligand_name']:<12} {affinity:>14}   {status}")
        print()

    print("Agent recommendation:")
    print("-" * 50)
    print(final_text or "(no response)")


if __name__ == "__main__":
    main()
