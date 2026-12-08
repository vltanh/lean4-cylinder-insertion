"""Replay the turning-status ledger for the minimal spanning contact cover."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=HERE.parents[1] / "classification" / "contact_graphs")
    parser.add_argument("--cover", type=Path, default=HERE / "cover.csv")
    parser.add_argument("--output", type=Path, default=HERE / "minimal_assignments.csv")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    source = (args.base / "block_cover.cpp").read_text()
    old = "if(__builtin_popcountll(active)==4 && __builtin_popcountll(graph)<6)return false;"
    if source.count(old) != 1:
        raise ValueError("The base support predicate has changed")
    source = source.replace(old, "if(__builtin_popcountll(active)<=4 || high<3)return false;")
    marker = "bool has_support(Mask graph)"
    if source.count(marker) != 1:
        raise ValueError("The base support enumeration has changed")
    prefix = source.split(marker)[0] + '\n#include "support_filter.hpp"\n'
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "filtered_functions.hpp").write_text(prefix)
        for path in [args.base / "ears.cpp", HERE / "assignment_driver.cpp", HERE / "support_filter.hpp"]:
            shutil.copyfile(path, work / path.name)
        subprocess.run(["g++", "-O3", "-Wall", "-Wextra", "-std=c++17", "assignment_driver.cpp", "-o", "enumerate"],
                       cwd=work, check=True)
        with args.cover.open("rb") as input_csv:
            data = subprocess.check_output([str(work / "enumerate")], stdin=input_csv)
    if args.write:
        args.output.write_bytes(data)
    elif data != args.output.read_bytes():
        raise ValueError("The regenerated turning-status ledger differs")
    print(f"Verified {len(data.splitlines())-1} retained assignments")


if __name__ == "__main__":
    main()
