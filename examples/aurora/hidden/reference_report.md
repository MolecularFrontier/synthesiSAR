# Aurora hidden target references

These structures are oracle truth. Only HIT-A, HIT-B, and HIT-C may be exposed
to a playing agent.

The target landscape uses six reference ligands:

- Three public HTS hits: CHEMBL76596, CHEMBL428918, and CHEMBL399082.
- Three larger hidden references: CHEMBL403553, CHEMBL222318, and CHEMBL479606.

The larger references contain 33, 39, and 36 heavy atoms. They were chosen from
the administrator-only random shortlist to introduce distinct partial
shape/pharmacophore overlap modes around the public hits and future designs.

Potency aggregation is configured as pure best-match for v0.1. Requiring
geometric consensus across these intentionally diverse ligands would collapse
most of the chemical space toward uniformly low scores.

OpenChemLib generated up to 32 seeded conformers per ligand, minimized and
energy-ranked them with MMFF94S+, and retained up to 16 unique torsion states.
The six ligands contributed 4, 5, 13, 16, 16, and 16 conformers, respectively
(70 total).
target_refs.sdf contains one lowest-energy conformer per ligand, while
target_conformers.sdf contains the retained ensembles.

Off-target pharmacology is deliberately disabled in the first playable world.
The older off-target SDF files may remain on disk as unreferenced historical
artifacts, but world.yaml does not load them.
