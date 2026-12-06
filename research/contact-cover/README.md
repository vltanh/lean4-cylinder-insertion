# Spanning contact graphs and turning assignments

For a maximizing representative with nine distinct directions and at least the insertion clearance, one can choose a connected, bridgeless contact graph. A positive equilibrium exists on a two-connected block. The [four-axis contradiction](../equilibrium/four-axis-exclusion.md) and the [two-anchor argument](../equilibrium/two-anchors.md) imply that the block must have at least five vertices and at least three vertices of degree at least three. A contact edge can have weight zero. A contact graph can therefore contain a four-clique or other excluded support as a proper subgraph.

Each row of `cover.csv` gives a set of mandatory contacts. The [turning assignments](turning_assignments.md) enumerate supports inside these masks and supply reference data for the [shared-contact proof](../shared-contacts/proof.md). A configuration with extra contacts can use a support that includes those contacts. The shared-contact proof excludes eleven-edge full contact graphs and gives a spanning cover using its additional geometric restrictions.

From the repository root, run the following with a C++17 compiler to regenerate and compare the two CSV tables.

```sh
python3 research/contact-cover/replay.py
python3 research/contact-cover/replay_assignments.py
```

The bounded real-algebraic critical systems and sector analyses are in `research/contact-cover/` in the [source bundle](../../IMPORT_STATUS.md).
