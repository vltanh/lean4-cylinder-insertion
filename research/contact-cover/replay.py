"""Rebuild the contact-graph cover after excluding four-vertex positive supports."""
import argparse
import collections
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "classification" / "contact_graphs"
OLD_RULE = "if(__builtin_popcountll(active)==4 && __builtin_popcountll(graph)<6)return false;"
NEW_RULE = "if(__builtin_popcountll(active)<=4 || high<3)return false;"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    source = (BASE / "block_cover.cpp").read_text()
    if source.count(OLD_RULE) != 1:
        raise ValueError("Original block-support test changed")
    with tempfile.TemporaryDirectory() as directory:
        build = Path(directory)
        shutil.copyfile(BASE / "ears.cpp", build / "ears.cpp")
        (build / "cover.cpp").write_text(source.replace(OLD_RULE, NEW_RULE))
        subprocess.run(["g++", "-O3", "-std=c++17", "cover.cpp", "-o", "cover"], cwd=build, check=True)
        with (BASE / "spanning_graphs.csv").open("rb") as inp:
            data = subprocess.check_output([str(build / "cover")], stdin=inp)
    output = HERE / "cover.csv"
    if args.write:
        output.write_bytes(data)
    elif output.read_bytes() != data:
        raise ValueError("Contact cover does not match its regeneration")
    rows = data.splitlines()
    print(dict(sorted(collections.Counter(int(r.split(b",")[-1]) for r in rows).items())))


if __name__ == "__main__":
    main()
