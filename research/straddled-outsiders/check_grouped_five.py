"""Exclude five straddled outsiders with the two specified parallel pairs."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess

from check_six import boxes, sine_table
from check_capacity import check as check_capacity

HERE = Path(__file__).resolve().parent


def check_band(task):
    executable, width = task
    pieces = list(boxes(width, 6, 12, 7))
    rows = [sine_table(), str(len(pieces))]
    rows.extend(" ".join(map(str, item)) for item in pieces)
    proc = subprocess.run([executable, str(width)], input="\n".join(rows) + "\n",
                          text=True, capture_output=True, check=True)
    if proc.stdout.strip() != f"{len(pieces)} boxes, excluded":
        raise ValueError(f"Unrecognized result for interval starting at {width}")
    return width, proc.stderr.strip()


def check(workers):
    check_capacity()
    with TemporaryDirectory() as directory:
        executable = Path(directory) / "grouped-five"
        subprocess.run(["c++", "-O3", "-std=c++17", "-fsanitize=undefined",
                        "-fno-sanitize-recover=all", HERE / "grouped_five.cpp",
                        "-o", executable], check=True)
        with ProcessPoolExecutor(workers) as pool:
            for width, detail in pool.map(check_band, [(executable, h) for h in range(63, 90)]):
                print(f"{width}–{width + 1} degrees, {detail}", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    check(parser.parse_args().workers)
