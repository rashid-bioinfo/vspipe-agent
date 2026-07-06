# vspipe-agent

An ADK agent that runs a real structure-based virtual screening pipeline —
Lipinski Rule-of-Five drug-likeness filtering plus real AutoDock Vina
docking — and explains the results in plain language. Built for the Kaggle
"5-Day AI Agents: Intensive Vibe Coding" capstone (track: **Agents for
Good**).

## Problem

Early-stage drug discovery triage means answering two questions for every
candidate compound: *is it drug-like?* (Lipinski's Rule of Five) and *does
it plausibly bind the target?* (docking). Doing this by hand, or clicking
through a desktop GUI one compound at a time, doesn't scale past a handful
of compounds, and the two checks are usually done as disconnected steps —
so a compound's docking score and its drug-likeness never get weighed
against each other in one place.

This project adapts the author's own published, peer-reviewed tool,
[VSpipe-GUI](https://github.com/rashid-bioinfo/vspipe-gui) (*Int. J. Mol.
Sci.* 2024, DOI 10.3390/ijms25042002) — a Tkinter desktop app that
orchestrates receptor prep → ligand prep (incl. Lipinski filtering) →
AutoDock docking → results ranking — into an ADK agent, so the same
pipeline can be driven conversationally, batch-screen a compound list in
one request, and have an LLM synthesize the affinity/drug-likeness
trade-off instead of leaving that judgment to the user.

## Why an agent, not just a script

The pipeline has a natural **deterministic-gate-before-expensive-step**
shape: Lipinski checking is cheap (pure RDKit, milliseconds), docking is
expensive (a real Vina subprocess run per ligand). That's the same
architectural pattern taught in this course via `ambient-expense-agent`'s
`$100` auto-approve threshold gating an LLM review step — applied here to a
completely different domain. The deterministic stages do the real chemistry
and never touch an LLM; the LLM only ever sees already-computed, validated
results and is used for what it's actually good at: explaining a trade-off
in plain language, not doing arithmetic or running a subprocess.

## Architecture

```
                         ┌───────────────┐
   natural language ───► │ parse_request │  Pydantic-validates the request;
   or JSON request       │ (deterministic)│  rejects malformed input before
                         └──────┬────────┘  anything expensive runs
                    valid │            │ invalid_input
                          ▼            ▼
                ┌──────────────────┐  ┌────────────────────┐
                │  screen_ligands  │  │ explain_invalid_input│
                │  (deterministic) │  └────────────────────┘
                │                  │
                │ for each ligand: │
                │  1. Lipinski     │ ◄── cheap gate (RDKit)
                │     (RDKit)      │
                │  2. prepare      │ ◄── Open Babel (PDB/SMILES → PDBQT)
                │  3. dock         │ ◄── real AutoDock Vina subprocess
                │  4. rank         │
                └────────┬─────────┘
                         ▼
              ┌────────────────────┐
              │  explain_results    │  LlmAgent — synthesizes a
              │  (LlmAgent)         │  recommendation from the ranked
              └────────────────────┘  ScreeningReport; never sees raw
                                       SMILES/receptor text directly
```

Implementation: `screening/workflow.py` (the ADK `Workflow` graph above),
`screening/{chem,prep,docking}.py` (RDKit / Open Babel / Vina), `app/agent.py`
(thin scaffold re-export shim).

## Course concepts demonstrated

| Concept | Where | How |
| --- | --- | --- |
| **Agent / multi-agent system (ADK)** | Code — `screening/workflow.py` | An ADK `Workflow` graph combining deterministic Python nodes with an `LlmAgent` synthesis step |
| **MCP Server** | Code — `mcp_server/server.py` | Wraps `calculate_lipinski`/`dock_ligand` as real MCP tools, calling the exact same functions the ADK Workflow uses — no duplicated pipeline logic |
| **Security features** | Code — `screening/schemas.py`, `prep.py`, `docking.py` | Pydantic validation of every external input (SMILES re-validated by RDKit's own parser), fixed-argument subprocess calls (no `shell=True`), per-request temp dirs (no caller-controlled paths), batch-size cap (`MAX_LIGANDS_PER_REQUEST`), subprocess timeouts |
| **Agent skills (Agents CLI)** | Code — `.agents/skills/virtual-screening/SKILL.md`, project scaffolded with `agents-cli` | A reusable skill documenting how to drive the pipeline |
| **Deployability** | Video, Code — `Dockerfile`, `deployment/terraform/` | See [Deployment](#deployment) below |

(≥3 required; this project demonstrates five of the six. Built with Claude
Code rather than Antigravity, so that sixth concept isn't claimed.)

## Setup

Requires `uv` and Homebrew (macOS) or your platform's equivalent package
manager.

```bash
# 1. System dependencies
brew install open-babel                    # ligand/receptor format conversion

# 2. AutoDock Vina — not packaged for Homebrew; download the official binary
#    for your platform from the AutoDock-Vina releases page and place it on
#    your PATH (or set VINA_BINARY to its path):
#    https://github.com/ccsb-scripps/AutoDock-Vina/releases
#    (this repo looks for `vina` on PATH, $VINA_BINARY, or ./bin/vina as a
#    local fallback — see screening/config.py)

# 3. Python project dependencies (installs RDKit too)
agents-cli install

# 4. Configure model access — copy .env.example to .env and either:
#    set GOOGLE_GENAI_USE_VERTEXAI=true + GOOGLE_CLOUD_PROJECT (Vertex AI), or
#    set GEMINI_API_KEY (Google AI Studio)
cp .env.example .env
```

## Running

Quickest way to see it work end-to-end (screens indinavir, aspirin, and
ibuprofen against the bundled 1HSG demo receptor, prints a readable summary
plus the agent's full recommendation, ~40s total):

```bash
uv run python run_demo.py
```

For interactive use:

```bash
agents-cli playground
```

Then send a screening request as JSON (the agent also explains how to
format one if you send anything else):

```json
{
  "receptor_pdb": "<paste PDB file text, or fetch one first>",
  "ligands": [
    {"name": "aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
    {"name": "ibuprofen", "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"}
  ],
  "reference_ligand_resname": "MK1",
  "strict_lipinski": false
}
```

## MCP Server

`mcp_server/server.py` exposes the same pipeline as two MCP tools —
`calculate_lipinski` and `dock_ligand` — so it's usable from any
MCP-compatible client (Claude Desktop, Claude Code, etc.), not just this ADK
agent. It calls the identical `screening/chem.py`/`prep.py`/`docking.py`
functions the Workflow uses; there is no separate copy of the pipeline
logic.

```bash
uv run python mcp_server/server.py   # runs over stdio
```

Point an MCP client's config at this command to use it, or see
`tests/integration/test_mcp_server.py` for programmatic usage examples.

## Demo dataset

`demo_data/1HSG.pdb` — a real HIV-1 protease structure from
[RCSB PDB](https://www.rcsb.org/structure/1HSG), co-crystallized with
indinavir (ligand code `MK1`). The docking box is *derived from the real
`MK1` atom coordinates in this file at runtime* (`screening/docking.py:derive_docking_box`),
not hardcoded from a tutorial.

The demo screens three real compounds (SMILES from PubChem) against it:
indinavir (the structure's own native ligand — docks far better than the
other two, but **fails** the Lipinski MW cutoff at 613.8 g/mol, a real,
well-documented example of the rule being a guideline, not an absolute
filter), aspirin, and ibuprofen (both Lipinski-compliant, both
comparatively weak binders in this pocket). See `demo_data/README.md`.

## Testing

```bash
uv run pytest tests/unit -v          # Lipinski correctness, input validation,
                                      # Vina-output parsing, box derivation
                                      # (no external binaries required)
uv run pytest tests/integration -v   # real Open Babel + Vina docking runs,
                                      # plus the real MCP server tool calls
agents-cli lint                      # ruff / ty / codespell
```

## Deployment

Scaffolded for **Cloud Run** (`agents-cli scaffold enhance . --deployment-target cloud_run`),
not Agent Runtime, because the container needs `vina` and `open-babel`
system binaries baked in — Cloud Run's bring-your-own-`Dockerfile` model
suits that better than Agent Runtime's more managed build. `Dockerfile`
installs Open Babel via `apt-get` and fetches the official precompiled
AutoDock Vina Linux binary directly from its GitHub release. Terraform
infra lives under `deployment/terraform/`.

Not deployed to a live public endpoint for this submission (not required
for judging — see the demo video for an architecture walkthrough instead).
To actually deploy: `gcloud config set project <your-project-id>` then
`agents-cli deploy`.

## Security notes

- Every external input (SMILES, PDB text, docking box) is a Pydantic model;
  SMILES are additionally re-validated by RDKit's own parser independently
  at each layer that consumes them (schema *and* `chem.py`), not trusted
  from a single validation point.
- `obabel`/`vina` are invoked with fixed argument lists — never `shell=True`
  — so a crafted ligand name or SMILES can't inject shell commands.
- All intermediate files are written to a per-request `tempfile.mkdtemp()`,
  never a caller-supplied path.
- Batch size (`MAX_LIGANDS_PER_REQUEST = 20`) and per-subprocess timeouts
  bound compute cost — docking is the expensive step here, playing the same
  role the $100 threshold does in the course's `ambient-expense-agent`.
- No API keys or credentials anywhere in this repository.

## Limitations / future work

Scoped out to meet the submission deadline:

- **PubChem name → SMILES lookup tool**, so users can say "screen aspirin"
  instead of pasting a SMILES string.
- **MGLTools-based receptor/ligand prep** (matching the original VSpipe-GUI
  pipeline exactly) — this project uses Open Babel instead, a lighter and
  faster-to-install dependency with a small trade-off in prep sophistication
  (e.g. no explicit Gasteiger charge assignment step).
- A second `LlmAgent` (e.g. suggesting structural modifications for
  Lipinski violators) for a more explicit multi-agent story.
- Live Cloud Run deployment (scaffolded and documented above, not executed
  for this submission).

## Attribution

Adapts the pipeline design from
[VSpipe-GUI](https://github.com/rashid-bioinfo/vspipe-gui) (same author).

## Reference

Hussain, R.; Hackett, A.S.; Álvarez-Carretero, S.; Tabernero, L.
**VSpipe-GUI, an Interactive Graphical User Interface for Virtual Screening
and Hit Selection.** *International Journal of Molecular Sciences* **2024**,
*25*, 2002. DOI: [10.3390/ijms25042002](https://doi.org/10.3390/ijms25042002).
