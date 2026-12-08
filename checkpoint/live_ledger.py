"""Combine the immutable baseline decisions with the replayed parallel-pair exclusions."""
import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = (
    ("2+2+1+1+1+1+1", "research/separated-pair-widths", ("certificates.json",)),
    ("2+2+1+1+1+1+1", "research/singleton-replacement", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-721-934-970", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-572-725", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-401-1016", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-253-576", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-406-451", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-4-45", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cell-489", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cell-612", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cell-498", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-1013", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-176-289", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-99", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-552-935", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-670-1011", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-279-488", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-723-1021", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-13-476", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-307", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-133-1006", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-85-536", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-1014", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-671-997", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-88-897", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cells-49-313", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-sign-5-506", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-cell-eight", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-mixed-orders", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/homogeneous-three-pair-cells", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-shared-orders", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/negative-exterior-pairs", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-straddled-incoming", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/nested-three-pair-cells", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/exterior-two-singletons", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-pair-order-extension", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/order-cover", ("certificates.json",)),
    ("2+2+1+1+1+1+1", "research/two-pair-refinement", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/half-side-cells", ("certificates.json",)),
    ("2+1+1+1+1+1+1+1", "research/one-doublet-cells", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-doublet-hemispheres", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/three-doublet-transfer", ("certificates.json", "direct_certificates.json")),
    ("2+2+2+1+1+1", "research/reflected-doublet-cells", ("certificates.json",)),
    ("2+2+2+1+1+1", "research/foot-triangle-cells", ("certificates.json", "cap-certificates.json")),
    ("2+2+1+1+1+1+1", "research/terminal-doublet-cells", ("certificates.json",)),
    ("2+2+1+1+1+1+1", "research/additional-doublet-cells", ("certificates.json",)),
    ("2+2+1+1+1+1+1", "research/wide-doublet-cells", ("certificates.json",)),
    ("2+2+1+1+1+1+1", "research/two-doublet-coverage", ("certificates.json",)),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", action="store_true", help="emit all 30,720 cell records")
    args = parser.parse_args()
    snapshot = json.loads((HERE/"ledger_snapshot.json").read_text())
    whole, partial = snapshot["whole_partition_exclusions"], snapshot["partial_partitions"]
    additions = 0
    proof_paths = set()
    for partition, directory, archives in CASES:
        new = [label for archive in archives
               for label in json.loads((HERE.parent / directory / archive).read_text())["targets"]]
        if len(set(new)) != len(new) or any(type(i) is not int or not 0 <= i < 1024 for i in new):
            raise ValueError(f"Duplicate or invalid new cell in {partition}")
        row = partial[partition]
        if set(new).intersection(i for group in row.values() for i in group):
            raise ValueError(f"New cell overlaps an existing exclusion in {partition}")
        proof = f"{directory}/README.md"
        row[proof] = new
        proof_paths.add(proof)
        additions += len(new)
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
                if closed.get(i) in proof_paths:
                    status = "excluded_new"
                out.writerow([row, i, status, closed.get(i, "")])
        else:
            print(f"{row}: {1024-len(closed)} open")
    if total != 3997-additions:
        raise ValueError("Open count disagrees with baseline and additions")
    if not args.csv:
        print(f"{additions} new exclusions; {total} open cells in the combined ledger")


if __name__ == "__main__":
    main()
