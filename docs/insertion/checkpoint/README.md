# Insertion case snapshot

The [case ledger](ledger_snapshot.json) gives the decisions recorded in the
source bundle. Its certificate paths refer to the bundle tree. The checker
validates the bookkeeping, and the [closure criterion](closure.md) describes
the geometric certification needed for each case. [Source bundle](../IMPORT_STATUS.md)

Run the snapshot check from the repository root.

```sh
python3 docs/insertion/checkpoint/check_snapshot.py
```

The checker accepts the `--csv` flag to print the expanded ledger.
[Chirality enumeration source](enumerate_chiralities.cpp)

To generate chirality representatives modulo reflection, build the enumerator
with a C++17 compiler.

```sh
mkdir -p "$HOME/.local/state/agent-scratch"
cylinder_build=$(mktemp -d "$HOME/.local/state/agent-scratch/cylinder-classes.XXXXXX")
g++ -O3 -std=c++17 docs/insertion/checkpoint/enumerate_chiralities.cpp -o "$cylinder_build/cylinder-classes"
"$cylinder_build/cylinder-classes" --up-to-reflection
```
