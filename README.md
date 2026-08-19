# SynthesiSAR

SynthesiSAR is a deterministic synthetic medicinal-chemistry world. It owns the hidden truth and the actions that change public project state; Prism and Structurized own analysis.

> Prism tells the agent what has happened. SynthesiSAR lets the agent make something happen.

## Current milestone

The world-builder vertical slice is executable:

- strict typed loading and validation of world.yaml;
- safe descriptor-formula expressions and dependency ordering;
- OpenChemLib descriptors and FFP512 fingerprints;
- streamed selection from a compressed ChEMBL TSV pool;
- starting-hit-balanced, Murcko-scaffold-diverse anchor selection;
- stable keyed Gaussian values for every endpoint and anchor;
- shared-neighbor calibration of normalized local random fields;
- deterministic frozen-ensemble PheSA consensus scoring;
- a self-contained hidden world.resolved.yaml;
- an initial public project state containing compounds, measurements, syntheses, and events;
- overwrite protection for already generated or evolving projects.

The intended dependency direction is:

    world.yaml -> hidden resolved world -> simulation actions -> public state -> PrismPack
                                                        ^              |
                                                        |              v
                                                   SynthesiSAR      Structurized

Synthesis/assay queues, the logical clock, PrismPack publishing, and the action-only MCP server are the next vertical slice.

## Build

This checkout targets the sibling OpenChemLib snapshot 2026.8.3-SNAPSHOT and Java 23.

    mvn -f ../openchemlib/pom.xml install -DskipTests
    mvn test

## Validate and build a world

Validate the administrator-authored specification:

    mvn -q exec:java \
      -Dexec.mainClass=tech.molecules.synthesisar.cli.SynthesiSarCli \
      -Dexec.args="validate examples/aurora/world.yaml"

Materialize its hidden truth and initial public state:

    mvn -q exec:java \
      -Dexec.mainClass=tech.molecules.synthesisar.cli.SynthesiSarCli \
      -Dexec.args="generate examples/aurora/world.yaml"

Generation refuses to overwrite an existing world. An intentional administrator rebuild requires the explicit force flag:

    mvn -q exec:java \
      -Dexec.mainClass=tech.molecules.synthesisar.cli.SynthesiSarCli \
      -Dexec.args="generate --force examples/aurora/world.yaml"

The v0.1 materialization contains:

    project/
    ├── world.yaml
    ├── hidden/
    │   ├── world.resolved.yaml
    │   ├── anchors.tsv.gz
    │   ├── target_refs.sdf
    │   └── target_conformers.sdf
    └── state/
        ├── project.json
        ├── compounds.tsv
        ├── measurements.tsv
        ├── syntheses.tsv
        ├── events.jsonl
        └── prism/

The anchor store is gzip-compressed TSV in v0.1 to keep the Java dependency surface small. It has a tested round-trip reader and records canonical structures, FFP512 fingerprints, neighborhood provenance, scaffolds, and frozen endpoint random values.

## PheSA ranked-bridge potency

The `ranked_bridge` consensus mode ranks a candidate's similarities to all frozen PheSA references. Linear terms reward its best matches, while a thresholded nonlinear bridge term rewards unusually strong overlap with several additional references:

    consensus:
      type: ranked_bridge
      similarity_cap: 0.75
      linear:
        - {rank: 1, weight: 1.5}
        - {rank: 2, weight: 1.0}
      bridge:
        ranks: [3, 4, 5]
        threshold: 0.40
        exponent: 2.0
        weight: 2.0
        max_contribution: 4.0
    transform:
      intercept: 4.0

For capped ranked similarities `u`, this evaluates `4 + 1.5*u1 + u2 + min(4, 2*sum(max(0, u_i^2 - 0.4^2)))` over bridge ranks 3–5. Capping prevents an exact reference match from automatically becoming highly potent; the bridge term creates rare high-potency regions for compounds that combine several reference pharmacophores.

Generated materializations are ignored by Git. Frozen reference SDFs and administrator-authored selections remain source assets. A playing agent must receive only the project brief and public state/PrismPack; it must never receive filesystem access to world.yaml, hidden/, or administrator candidate lists.
