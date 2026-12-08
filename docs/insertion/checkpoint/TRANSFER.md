# Connector transfer status

Thirteen original files from local commit `ce912f9` have now been imported at their original paths, with their Git blob IDs checked byte-for-byte against the bundle. These include the five files in `research/six-coplanar/`, the shared seven-axis verifier, basic geometric proof, affine equilibrium proof, the rook-graph proof statement, and four files in `research/equilibrium/`.

From the repository root, run `python3 docs/insertion/research/six-coplanar/replay.py --check-table` for the rational constants and 48-sector table; omit `--check-table` for the interval computation itself. The full theorem also relies on the parallel-triple and four-doublet exclusions in the bundle. Some linked proof dependencies and datasets remain absent from GitHub.

The complete 3,987-file, 33-commit source bundle has NOT been imported. The connector supports inline text/base64 blobs but has no local-file or bundle push input. See [IMPORT_STATUS.md](../IMPORT_STATUS.md) for the remaining import procedure. No new mathematical exclusions are claimed in this transfer.