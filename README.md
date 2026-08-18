# SynthesiSAR

SynthesiSAR is a deterministic synthetic medicinal-chemistry world. It owns the hidden truth and the actions that change public project state; Prism and Structurized own analysis.

> Prism tells the agent what has happened. SynthesiSAR lets the agent make something happen.

## Current milestone

The first executable slice implements the pieces on which every later oracle depends:

- strict loading of the public `world.yaml` vocabulary;
- safe arithmetic expressions (no Java or scripting `eval`);
- automatic dependency ordering between formula endpoints;
- OpenChemLib molecular descriptors and FFP512 fingerprints;
- normalized, fingerprint-local hidden random fields;
- stable keyed Gaussian values derived from the project seed.

PheSA consensus evaluation, the persistent event/state model, queues, PrismPack publishing, and the action-only MCP server are the next vertical slices. The intended dependency direction is:

```text
world.yaml -> hidden resolved world -> simulation actions -> public state -> PrismPack
                                                    ^              |
                                                    |              v
                                               SynthesiSAR      Structurized
```

## Build

This checkout currently targets the sibling OpenChemLib snapshot `2026.8.3-SNAPSHOT` and Java 23.

```bash
mvn -f ../openchemlib/pom.xml install -DskipTests
mvn test
```

## World validation

The example contains formula dependencies (`logd -> solubility`) and is usable as a small contract fixture:

```bash
mvn -q exec:java \
  -Dexec.mainClass=tech.molecules.synthesisar.cli.SynthesiSarCli \
  -Dexec.args="validate examples/aurora/world.yaml"
```

Generated `hidden/` and `state/` directories are ignored by default. A deployed agent must only be given the project brief and public state/PrismPack; it must never receive filesystem access to `world.yaml` or `hidden/`.
