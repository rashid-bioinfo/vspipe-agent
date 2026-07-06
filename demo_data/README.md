# Demo dataset

Real, public data used for local testing and the demo video — not
fabricated placeholders.

- `1HSG.pdb` — HIV-1 protease crystal structure, downloaded from
  [RCSB PDB](https://www.rcsb.org/structure/1HSG). Co-crystallized with
  indinavir (ligand code `MK1`).
- Docking box is derived at runtime from the real `MK1` atom coordinates in
  this file (see `screening/docking.py:derive_docking_box`), not hardcoded.
- Demo ligands (SMILES fetched from PubChem):
  - Indinavir — the actual native ligand for this structure; expected to
    dock well, but **violates** Lipinski's Rule of Five (MW 613.8 > 500) —
    a real, well-known example of why Lipinski is a guideline, not an
    absolute filter.
  - Aspirin, Ibuprofen — small, Lipinski-compliant drugs, included as a
    contrast (expected to be weak binders against this specific pocket).
