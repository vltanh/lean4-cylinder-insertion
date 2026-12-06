# Partial research snapshot

See [import status](../IMPORT_STATUS.md) for full-history import instructions. This directory contains a compact exact index of the local case ledger and the original chirality enumeration program. It is not a substitute for the full certificate archive.

```sh
python3 checkpoint/check_snapshot.py --csv > /tmp/cylinder-cases.csv
g++ -O3 -std=c++17 checkpoint/enumerate_chiralities.cpp -o /tmp/cylinder-classes
/tmp/cylinder-classes --up-to-reflection > /tmp/cylinder-sign-classes.txt
```

The snapshot records 3,997 open entries. See [closure criterion](closure.md). The certificate paths are from the full bundle; they will become available after the import. The snapshot check confirms bookkeeping only.
