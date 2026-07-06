---
name: virtual-screening
description: Runs the VSpipe structure-based virtual screening pipeline (Lipinski Rule-of-Five filtering + real AutoDock Vina docking) against a receptor and a batch of candidate ligands. Use this when the user wants to evaluate drug-likeness or predicted binding affinity for one or more compounds against a protein target.
---

# Virtual Screening Skill

Wraps the `vspipe-agent` pipeline (adapted from the published VSpipe-GUI
tool, Int. J. Mol. Sci. 2024) so an agent can run structure-based virtual
screening without re-deriving the pipeline from scratch each time.

## When to use this

The user provides (or asks you to fetch) a receptor structure (PDB text or a
PDB ID) and one or more candidate ligands (SMILES), and wants to know which
are drug-like and/or predicted to bind well.

## Instructions

1. **Obtain a receptor PDB.** If the user gives a PDB ID instead of raw
   text, fetch it from `https://files.rcsb.org/download/<PDB_ID>.pdb`
   (public, no auth needed).
2. **Identify the docking box source.** If the receptor has a
   co-crystallized reference ligand (a HETATM residue you can name, e.g.
   `MK1` for 1HSG), pass its `reference_ligand_resname` so the box is
   derived from real pocket coordinates — do not guess coordinates from
   memory. Otherwise, an explicit `docking_box` must be supplied.
3. **Build a `ScreeningRequest`** (see `screening/schemas.py`): receptor PDB
   text, a list of `{name, smiles}` ligands (max 20 per request — this is
   enforced, not a suggestion), and either the box or the reference ligand
   resname. Set `strict_lipinski=true` only if the user explicitly wants
   docking skipped for Lipinski violators (it's a real drug-discovery
   guideline, not an absolute filter — most workflows still want to see the
   docking score even for a Lipinski violator, as with indinavir in the
   bundled demo case).
4. **Run the workflow** (`app/agent.py` → `screening.workflow.root_agent`).
   It deterministically computes Lipinski descriptors, runs real Open
   Babel + AutoDock Vina docking, ranks hits, then has an LLM explain the
   trade-offs (affinity vs. drug-likeness) in plain language.
5. **Report results honestly.** Never fabricate a binding affinity or
   Lipinski value — they come from real RDKit/Vina computation. If a tool
   call fails (e.g. `obabel`/`vina` not installed — see the main
   `README.md` setup section), surface the actual error rather than
   guessing a plausible-looking number.

## Reference example

The bundled demo case (`demo_data/`) screens indinavir, aspirin, and
ibuprofen against 1HSG (HIV-1 protease). Indinavir — the receptor's actual
native ligand — docks far better than the other two but violates Lipinski's
Rule of Five on molecular weight, a real illustration of why the rule is a
guideline rather than an absolute cutoff.
