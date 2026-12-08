"""Verify lower bounds on pivot width with four or five straddled outsiders."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_capacity import check as check_capacity
from check_six import boxes, sine_table

HERE = Path(__file__).resolve().parent


def check_band(task):
    binary, count, width = task
    poses = list(boxes(width, 5, 8, 6))
    payload = [sine_table(), str(len(poses))]
    payload.extend(" ".join(map(str, pose)) for pose in poses)
    result = subprocess.run([binary, str(width), str(count)], text=True, check=True,
                            input="\n".join(payload) + "\n", capture_output=True)
    if result.stdout.strip() != f"{len(poses)} boxes, excluded":
        raise ValueError(result.stdout)
    return f"{count} outsiders, half-width [{width}, {width+1}]: {result.stderr.strip()}"


def check(workers):
    check_capacity()
    subprocess.run([sys.executable, HERE.parent/"direction-caps"/"check.py"], check=True)
    # tan(1.375 degrees) < 1/40 by sin(x) <= x, cos(x) >= 1-x^2/2.
    x = Fraction(11, 8) * Fraction(355, 113) / 180
    assert 40*x < 1-x*x/2
    x = 7 * Fraction(355, 113) / 180
    assert 8*x < 1-x*x/2
    with TemporaryDirectory() as work:
        binary = Path(work)/"straddled-width"
        subprocess.run(["c++", "-O3", "-std=c++17", "-fsanitize=undefined",
                        "-fno-sanitize-recover=all", HERE/"six_outsiders.cpp", "-o", binary],
                       check=True)
        tasks = [(binary, 4, h) for h in range(51, 62)]
        tasks.extend((binary, 5, h) for h in range(63, 68))
        with ProcessPoolExecutor(workers) as pool:
            for result in pool.map(check_band, tasks):
                print(result, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    check(parser.parse_args().workers)
