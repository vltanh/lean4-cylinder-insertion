# Partial research snapshot

See [import status](../IMPORT_STATUS.md) for full-history import instructions. This directory contains a compact exact index of the local case ledger and the original chirality enumeration program. It is not a substitute for the full certificate archive.

```sh
mkdir -p "$HOME/.local/state/agent-scratch"
cylinder_audit=$(mktemp -d -p "$HOME/.local/state/agent-scratch" cylinder-audit.XXXXXXXX)
python3 checkpoint/check_snapshot.py --csv > "$cylinder_audit/cases.csv"
g++ -O3 -std=c++17 checkpoint/enumerate_chiralities.cpp -o "$cylinder_audit/classes"
"$cylinder_audit/classes" --up-to-reflection > "$cylinder_audit/sign-classes.txt"
```

The [closure criterion](closure.md) describes how the snapshot enters an exhaustive proof. Run `python3 checkpoint/check_sources.py` for a manifest of the snapshot proof paths and the named rook-graph replay inputs. The manifest lists the workspace hashes and compares them with the original Git blobs whenever the source commit is available. Certificate validity is determined by the corresponding mathematical replay.
