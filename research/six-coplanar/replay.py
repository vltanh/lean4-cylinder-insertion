"""Replay the complete six-horizontal-axis exclusion from its closed initial boxes."""
import argparse
import concurrent.futures
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "cover.csv"
FIELDS = ("upper_wide", "lower_anchor", "poses", "domains", "pose_refinements", "maximum_depth")


def parameters(wide):
    # Upper extreme is wide if exactly one is wide. The analytic argument
    # already excludes the wide/wide case.
    return (24, 24, 2) if wide else (28, 24, 6)


def expected():
    return [(wide, azimuth*offsets + j)
            for wide in (0, 1)
            for _, azimuths, offsets in (parameters(wide),)
            for azimuth in range(azimuths//2)
            for j in range(offsets//2, offsets)]


def parse(line, wide, index):
    words = line.split()
    if words[:6] != ["PASS", "0", str(wide), "0", str(index), str(index+1)]:
        raise ValueError(line)
    if words[6::2] != ["poses", "domains", "expansions", "depth"]:
        raise ValueError(line)
    return dict(zip(FIELDS, [wide, index] + list(map(int, words[7::2]))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--check-table", action="store_true",
                        help="check archived coverage without replaying interval subdivisions")
    args = parser.parse_args()
    subprocess.run([sys.executable, str(HERE / "constants.py")], check=True)
    with RESULTS.open() as f:
        rows = [{k: int(v) for k, v in r.items()} for r in csv.DictReader(f)]
    keys = [(r["upper_wide"], r["lower_anchor"]) for r in rows]
    if keys != expected() or any(r["domains"] <= 0 for r in rows):
        raise ValueError("Missing or duplicated initial boxes")
    if not args.check_table:
        with tempfile.TemporaryDirectory() as directory:
            binary = Path(directory) / "six"
            subprocess.run(["g++", "-std=c++17", "-O3", "-fsanitize=undefined",
                            "-fno-sanitize-recover=undefined", str(HERE / "verify.cpp"),
                            "-lgmpxx", "-lgmp", "-o", str(binary)], check=True)
            def run(key):
                wide, i = key
                result = subprocess.check_output([str(binary), *map(str, parameters(wide)),
                    "1", "0", str(wide), "0", str(i), str(i+1)], text=True)
                return parse(result.splitlines()[-1], wide, i)
            with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
                if list(executor.map(run, keys)) != rows:
                    raise ValueError("Box replay differs from archived results")
    for wide in (0, 1):
        subset = [r for r in rows if r["upper_wide"] == wide]
        print(f"Upper wide = {wide}: {len(subset)} index ranges, "
              f"{sum(r['domains'] for r in subset):,} domains")


if __name__ == "__main__":
    main()
