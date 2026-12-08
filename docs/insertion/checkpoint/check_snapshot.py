"""Validate the compact status snapshot; optionally emit its expanded CSV."""
import csv
import json
import sys
from pathlib import Path

def partitions(n, m):
    if n == 0:
        yield ()
    for k in range(min(n, m), 0, -1):
        for tail in partitions(n-k, k):
            yield (k,) + tail

d = json.loads(Path(__file__).with_name("ledger_snapshot.json").read_text())
whole = d["whole_partition_exclusions"]
partial = d["partial_partitions"]
assert set(whole).isdisjoint(partial)
assert set(whole) | set(partial) == {"+".join(map(str,p)) for p in partitions(9,9)}
assert len(whole) == 26
counts = {}
rows = []
for p, proof in whole.items():
    rows.extend((p, i, "excluded", proof) for i in range(1024))
for p, groups in partial.items():
    closed = {}
    for proof, ids in groups.items():
        for i in ids:
            assert 0 <= i < 1024 and i not in closed
            closed[i] = proof
    counts[p] = 1024-len(closed)
    rows.extend((p, i, "excluded" if i in closed else "open", closed.get(i, "open")) for i in range(1024))
assert list(counts.values()) == [953,1008,1018,1018]
assert len(rows) == 30720
assert sum(counts.values()) == 3997
print(f"{len(rows)} entries: {len(rows)-sum(counts.values())} excluded, {sum(counts.values())} open", file=sys.stderr)
if "--csv" in sys.argv:
    w = csv.writer(sys.stdout)
    w.writerow(("parallel_multiplicities","sign_class_id","decision","certificate_or_open"))
    w.writerows(rows)
