"""Combine the immutable baseline decisions with the replayed three-doublet exclusions."""
import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROOF = "research/three-doublet-hemispheres/README.md"
CERTIFICATES = HERE.parent / "research/three-doublet-hemispheres/certificates.json"
THREE_PAIRS = "2+2+2+1+1+1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", action="store_true", help="emit all 30,720 cell records")
    args = parser.parse_args()
    snapshot = json.loads((HERE/"ledger_snapshot.json").read_text())
    new = json.loads(CERTIFICATES.read_text())["targets"]
    if len(set(new)) != len(new) or any(type(i) is not int or not 0 <= i < 1024 for i in new):
        raise ValueError("Duplicate or invalid new cell")
    whole, partial = snapshot["whole_partition_exclusions"], snapshot["partial_partitions"]
    target_row = partial[THREE_PAIRS]
    if set(new).intersection(i for group in target_row.values() for i in group):
        raise ValueError("New cell overlaps a baseline exclusion")
    target_row[PROOF] = new
    out = csv.writer(sys.stdout, lineterminator="\n")
    if args.csv:
        out.writerow(["parallel_multiplicities", "sign_class_id", "status", "proof"])
        for row, proof in whole.items():
            out.writerows((row, i, "excluded_baseline", proof) for i in range(1024))
    total = 0
    for row, groups in partial.items():
        closed = {i: proof for proof, ids in groups.items() for i in ids}
        if len(closed) != sum(map(len, groups.values())):
            raise ValueError(f"Duplicate exclusion in {row}")
        total += 1024-len(closed)
        if args.csv:
            for i in range(1024):
                status = "open" if i not in closed else "excluded_baseline"
                if closed.get(i) == PROOF:
                    status = "excluded_new"
                out.writerow([row, i, status, closed.get(i, "")])
        else:
            print(f"{row}: {1024-len(closed)} open")
    if total != 3997-len(new):
        raise ValueError("Open count disagrees with baseline and additions")
    if not args.csv:
        print(f"{len(new)} new exclusions; {total} open cells in the combined ledger")


if __name__ == "__main__":
    main()
