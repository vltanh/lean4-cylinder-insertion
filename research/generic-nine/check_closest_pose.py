"""Verify a seven-outsider exclusion using the pinned PR #4 Fourier certificate."""

import argparse
from fractions import Fraction as F
from hashlib import sha1
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


PR4 = "08197a02ce7462d86fb8f9ef2cba13d53373a5cc"
BLOBS = {
  "research/rotation-kernel/verify.py": "f4936f5e2340baddcd2c6cc00aaef925e0ce7efd",
  "research/foot-distance-kernel/anchor_cells.py": "bead23975ded85aafbc3baf997976496bfbb4ea0",
  "research/foot-distance-kernel/anchor_quaternion.py": "7dbccaece44007792117fd1c7235469593d2474a",
  "research/foot-distance-kernel/bernstein_cover.cpp": "aa21c41ea6295adb60fe8b3b0a87dfa397064753",
  "research/foot-distance-kernel/check_foot_kernel.py": "0391cb8a9174a62dbc2933e9eb2b188b51fe0d3a",
  "research/foot-distance-kernel/check_frame_moments.py": "805b379f43d9243d32123ab4574a041f0a84d5ff",
  "research/foot-distance-kernel/close-54925.json": "d2aea37294c16bb406762c457ea04234f0595128",
  "research/foot-distance-kernel/root_ledger.py": "4096aca260522d4702cfa122794667d067dd0f89",
  "research/foot-distance-kernel/anchored-moment/cover.cpp": "009b53fbbe5b6a9eb5dab2d75f0958737ee0178b",
  "research/foot-distance-kernel/anchored-moment/pair_bound.py": "b5147d3797556c787b692c7738b8a4a780eb3170",
  "research/foot-distance-kernel/anchored-moment/potential.py": "ef2e62f402e11d4c6710c7a2d8488d493689b869",
  "research/foot-distance-kernel/anchored-moment/replay.py": "253dd791cdbf5d72cfb3087d9f60dbf8ed41c7b7",
  "research/foot-distance-kernel/anchored-moment/kernel-14-dot574.json": "f07f0fde5b83f060fa10e6fc0b3ed87a80aa8cc7",
  "research/foot-distance-kernel/anchored-moment/subcell-09-03-14.json": "793225d2932098a73e811d609200ebea363429ff"
}


def check_anchor():
    # The closest-foot dot decreases with b,e and increases with c in this chart.
    b, c, e = F(19, 64), F(6, 64), F(29, 64)
    def dot(b, c, e):
        return (1+c*c-b*b-e*e) / (1+c*c+b*b+e*e)
    assert dot(b, c, e) == F(1465, 2667) < F(287, 500)
    minimum_squared = 4*b*b*e*e / ((b*b+c*c)*(1+e*e))
    assert minimum_squared == F(1214404, 1959989) > F(61, 100) > F(76536, 100000)**2
    # An interior anchor passes even the stronger previously proved lower bound.
    step = F(1, 10**6)
    b, c, e = b+step, c-step, e+step
    assert F(2197, 4000) < dot(b, c, e)
    distance_squared = 4*b*b*e*e / ((b*b+c*c)*(1+e*e))
    assert F(61, 100) < distance_squared < 2
    assert (2 - F(61, 100))**2 < 2
    # All three boxes are disjoint and their analytic dot maxima are achieved
    # at the smallest b,e and largest c.
    for denominator, lower_corner in [(64, (19, 5, 29)), (128, (36, 5, 59)),
                                      (256, (75, 6, 116))]:
        b0, c0, e0 = (F(i, denominator) for i in lower_corner)
        cap = dot(b0, c0 + F(1, denominator), e0)
        assert F("0.54926") < cap < F("0.54931")


def check_global_cutoffs(moment, native):
    # Keep the published pair kernel fixed and change the tested domain.
    blocks = json.loads((moment.parent / "close-54925.json").read_text())["blocks"]
    source_path = moment / "pair_bound.py"
    source = source_path.read_text()
    original = "Fraction(7653,10000)*verifier.tensor(d,d,one)"
    if source.count(original) != 1:
        raise ValueError("Unexpected clearance-domain formula")
    for name, clearance, cutoff in [
        ("published", "Fraction(7653,10000)", F("0.54926")),
        ("octagonal", "Fraction(76536,100000)", F("0.54931")),
    ]:
        # The only change to the verified pair-domain checker is the rational
        # clearance constant multiplying the known positive denominator.
        module_path = moment / (name + "_pair_bound.py")
        module_path.write_text(source.replace(original, clearance+"*verifier.tensor(d,d,one)"))
        spec = spec_from_file_location(name + "_pair_bound", module_path)
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        module.check(blocks, cutoff, F(-1, 8), native, angular_partition=True)
        print(f"Verified closest-foot dot > {cutoff} at {clearance}.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pr4", type=Path, help=f"source checkout or source archive of {PR4}")
    checkout = parser.parse_args().pr4
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    check_anchor()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for path, expected in BLOBS.items():
            data = (checkout / path).read_bytes()
            digest = sha1(f"blob {len(data)}\0".encode("ascii") + data).hexdigest()
            if digest != expected:
                raise ValueError(f"{path} differs from the pinned PR #4 source")
            target = root / path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        directory = root / "research/foot-distance-kernel"
        moment = directory / "anchored-moment"
        source = json.loads((moment / "subcell-09-03-14.json").read_text())
        source.update(cube=[19, 5, 29], depth=6)
        record = moment / "new-pose.json"
        record.write_text(json.dumps(source))
        native, cover = root / "bernstein.so", root / "moment-cover"
        flags = ["c++", "-O3", "-std=c++17", "-fsanitize=undefined", "-fno-sanitize-recover=all"]
        subprocess.run([*flags, "-shared", "-fPIC", directory / "bernstein_cover.cpp",
                        "-o", native], check=True)
        subprocess.run([*flags, moment / "cover.cpp", "-o", cover], check=True)
        check_global_cutoffs(moment, native)
        subprocess.run([sys.executable, moment / "replay.py", record,
                        "--native", native, "--cover", cover], check=True)


if __name__ == "__main__":
    main()
