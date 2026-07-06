# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Virtual screening ADK Workflow.

Mirrors the course's ambient-expense-agent pattern: cheap deterministic
checks gate an expensive step, and an LlmAgent only sees the work after the
deterministic stages have already run. Here, Lipinski screening (cheap) runs
before docking (expensive, real AutoDock Vina subprocess calls), and the
final LlmAgent only synthesizes a natural-language recommendation from
already-computed, already-validated results — it never sees raw SMILES or
receptor text directly.
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path
from typing import Any

from google.adk.agents import LlmAgent
from google.adk.apps import App
from google.adk.events.event import Event
from google.adk.models import Gemini
from google.adk.workflow import Workflow
from google.genai import types
from pydantic import ValidationError

from screening.chem import calculate_lipinski, count_heavy_atoms
from screening.docking import derive_docking_box, run_vina
from screening.prep import prepare_ligand, prepare_receptor
from screening.schemas import (
    DockingResult,
    HitReport,
    ScreeningReport,
    ScreeningRequest,
)

MODEL_NAME = "gemini-flash-latest"
APP_NAME = "app"


def _content_text(node_input: Any) -> str:
    """Extracts text from ADK Content, a dict, or a plain string."""
    if isinstance(node_input, str):
        return node_input
    if isinstance(node_input, dict):
        return json.dumps(node_input)
    parts = getattr(node_input, "parts", None) or []
    text_parts = [part.text for part in parts if getattr(part, "text", None)]
    if text_parts:
        return "\n".join(text_parts)
    raise ValueError("Screening request must be JSON text or a JSON-like dict.")


_EXAMPLE_REQUEST = json.dumps(
    {
        "receptor_pdb": "<PDB file text>",
        "ligands": [{"name": "aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}],
        "reference_ligand_resname": "MK1",
        "strict_lipinski": False,
    },
    indent=2,
)


def parse_request(node_input: Any) -> Event:
    """Validates the incoming payload against ScreeningRequest before anything runs."""
    raw_text = _content_text(node_input).strip()
    try:
        payload = json.loads(raw_text)
        request = ScreeningRequest(**payload)
    except (json.JSONDecodeError, ValidationError, TypeError) as exc:
        message = (
            f"Could not parse a screening request ({type(exc).__name__}: {exc}). "
            f"Expected a JSON object like:\n{_EXAMPLE_REQUEST}"
        )
        return Event(
            output={"error": type(exc).__name__, "message": message},
            route="invalid_input",  # ty: ignore[unknown-argument]
            content=types.Content(
                role="model", parts=[types.Part.from_text(text=message)]
            ),
        )

    return Event(output=request.model_dump(), route="valid")  # ty: ignore[unknown-argument]


def explain_invalid_input(node_input: dict[str, Any]) -> Event:
    """Returns the parse-error message directly (playground-friendly)."""
    message = node_input["message"]
    return Event(
        output=node_input,
        content=types.Content(role="model", parts=[types.Part.from_text(text=message)]),
    )


def screen_ligands(node_input: dict[str, Any]) -> Event:
    """Runs the full deterministic pipeline: Lipinski gate, prep, and docking.

    Batch size is already bounded by ScreeningRequest's own validator
    (MAX_LIGANDS_PER_REQUEST) before this node ever runs.
    """
    request = ScreeningRequest(**node_input)
    hits: list[HitReport] = []

    with tempfile.TemporaryDirectory(prefix="vspipe-") as tmp:
        work_dir = Path(tmp)
        receptor_pdbqt = prepare_receptor(request.receptor_pdb, work_dir)
        box = request.docking_box or derive_docking_box(
            request.receptor_pdb, request.reference_ligand_resname
        )

        for ligand in request.ligands:
            lipinski = calculate_lipinski(ligand)

            if request.strict_lipinski and lipinski.violations:
                hits.append(
                    HitReport(
                        ligand_name=ligand.name,
                        lipinski=lipinski,
                        skipped_docking_reason=(
                            "Skipped docking: strict_lipinski=True and this "
                            "ligand violates Lipinski's Rule of Five."
                        ),
                    )
                )
                continue

            ligand_pdbqt = prepare_ligand(ligand.smiles, ligand.name, work_dir)
            affinity = run_vina(receptor_pdbqt, ligand_pdbqt, box, work_dir)
            heavy_atoms = count_heavy_atoms(ligand.smiles)
            docking = DockingResult(
                ligand_name=ligand.name,
                best_affinity_kcal_mol=affinity,
                num_heavy_atoms=heavy_atoms,
            )
            hits.append(
                HitReport(ligand_name=ligand.name, lipinski=lipinski, docking=docking)
            )

    # Rank: docked hits first (best/most negative affinity first), then any
    # skipped-by-gate ligands at the end.
    hits.sort(
        key=lambda h: h.docking.best_affinity_kcal_mol if h.docking else float("inf")
    )
    report = ScreeningReport(hits=hits)
    return Event(
        output=report.model_dump(),
        state={"screening_report": report.model_dump()},  # ty: ignore[unknown-argument]
    )


explain_results_agent = LlmAgent(
    name="explain_results",
    model=Gemini(
        model=MODEL_NAME,
        retry_options=types.HttpRetryOptions(attempts=3),
    ),
    instruction=(
        "You are a computational chemist explaining virtual screening results "
        "to a colleague. You are given a ScreeningReport JSON with one HitReport "
        "per ligand: each has a Lipinski Rule-of-Five result (violations list; "
        "empty means compliant) and, if docking wasn't skipped, a docking result "
        "(best_affinity_kcal_mol — more negative is a stronger predicted binder; "
        "num_heavy_atoms). Write a concise recommendation: which ligand(s) look "
        "most promising and why, explicitly weighing binding affinity against "
        "drug-likeness (flag any Lipinski violations in plain language — do not "
        "silently ignore them even if the affinity is excellent). If a ligand's "
        "docking was skipped, say why. Do not invent numbers not present in the "
        "input."
    ),
)


root_agent = Workflow(
    name="vspipe_screening_workflow",
    description=(
        "Virtual screening workflow: validates a receptor+ligand batch, "
        "computes Lipinski Rule-of-Five descriptors, runs real AutoDock Vina "
        "docking, ranks hits, and has an LLM explain the trade-offs."
    ),
    edges=[
        ("START", parse_request),
        (
            parse_request,
            {
                "valid": screen_ligands,
                "invalid_input": explain_invalid_input,
            },
        ),
        (screen_ligands, explain_results_agent),
    ],
)

app = App(
    root_agent=root_agent,
    name=APP_NAME,
)
