"""Replay the historical split and compact graphs for the quantitative triple cap."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from three_cap import hard_bounds

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GEOM = ROOT / "classification/geometry"
COMPACT = GEOM / "contact_triple/compact-source"
SOURCES = {
    "verify_one": "one_isolate",
    "verify_four_splitters": "four_splitters",
    "verify_oneangle_seed": "triple_subcases",
    "splitcounts": "triple_next",
    "splitpair": "triple_next",
}
CONTACT_PROGRAMS = ("contact", "strongcontact", "markcontact", "quickcontact",
                    "extreme", "group3", "compact_sparse")


def audit():
    hard_bounds()
    for row in (HERE / "three_sources.sha256").read_text().splitlines():
        digest, name = row.split(maxsplit=1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(f"Source digest mismatch for {name}")
    for name in CONTACT_PROGRAMS:
        text = (COMPACT / f"{name}.cpp").read_text()
        if "dlo=76536*Q/100000,dhi=(76537*Q+99999)/100000" not in text:
            raise RuntimeError(f"Missing contact band in {name}")
    print("Verified historical source digests and all seven contact bands.", flush=True)


def compile_one(name, source, work):
    cmd = ["c++", "-O3", "-std=c++17"]
    if name in CONTACT_PROGRAMS or name == "splitpair":
        cmd.extend(["-mbmi2", "-mpopcnt", "-fopenmp"])
    if name in ("verify_one", "verify_four_splitters"):
        cmd.extend(["-fsanitize=undefined", "-fno-sanitize-recover=undefined"])
    subprocess.run(cmd + [str(source), "-lgmpxx", "-lgmp", "-o", str(work / name)], check=True)


def run(work, name, arguments, output=None):
    cmd = [str(work / name), *map(str, arguments)]
    if output is None:
        subprocess.run(cmd, cwd=work, check=True)
    else:
        with (work / output).open("w") as stream:
            subprocess.run(cmd, cwd=work, stdout=stream, check=True)


def terminal(work, filename, expected):
    with (work / filename).open("rb") as stream:
        size = stream.seek(0, 2)
        stream.seek(max(0, size-512))
        rows = stream.read().splitlines()
    if not rows or rows[-1].decode() != expected:
        raise ValueError(f"Unresolved terminal result in {filename}")


def split(work):
    for b in (17, 18):
        output = f"oneangle96_{b}.csv"
        run(work, "verify_oneangle_seed", [96, b, "general"], output)
        terminal(work, output, f"result,{b},0")
    run(work, "verify_oneangle_seed", [64, 16, "core"], "oneangle64_16.dat")
    run(work, "verify_oneangle_seed", [128, 16, "core", "oneangle64_16.dat"],
        "oneangle128_16.dat")
    terminal(work, "oneangle128_16.dat", "result,16,0")
    for b in (13, 14, 15):
        modes = [(96, "all5"), (96, "same4")]
        if b == 15:
            modes.append((128, "all4"))
        for level, mode in modes:
            out = f"splitcounts_{level}_{b}_{mode}.csv"
            run(work, "splitcounts", [level, b, mode], out)
            terminal(work, out, f"result,{b},0")
        for mode in ("same", "opposite"):
            if mode == "opposite" and b == 15:
                continue
            levels = (64, 128) if mode == "same" else (64, 128, 256)
            parent = []
            for level in levels:
                out = f"splitpair_{level}_{b}_{mode}.dat"
                run(work, "splitpair", [level, b, out, mode, *parent])
                parent = [out]
            terminal(work, out, "end 0 0")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--stage", choices=("audit", "compile", "prelim", "split", "compact", "all"),
                        default="audit")
    args = parser.parse_args()
    audit()
    if args.stage == "audit":
        return
    if args.work is None:
        parser.error("Set --work to a directory for generated executables and intermediate cores")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    early = args.stage in ("compile", "prelim", "all")
    split_stage = args.stage in ("compile", "split", "all")
    for name, folder in SOURCES.items():
        needed = early if name in ("verify_one", "verify_four_splitters") else split_stage
        if needed:
            compile_one(name, GEOM / folder / f"{name}.cpp", work)
    if args.stage == "compile":
        for name in CONTACT_PROGRAMS:
            compile_one(name, COMPACT / f"{name}.cpp", work)
        return
    if early:
        run(work, "verify_one", [])
        for sector in range(16):
            run(work, "verify_four_splitters", [sector])
    if split_stage:
        split(work)
    if args.stage in ("compact", "all"):
        target = work / "compact"
        target.mkdir(exist_ok=True)
        for f in COMPACT.iterdir():
            if f.suffix in {".sh", ".py", ".cpp"}:
                shutil.copy2(f, target / f.name)
        # The unmodified historical shell script calls its interpreter "python".
        with TemporaryDirectory() as shim:
            (Path(shim) / "python").symlink_to(sys.executable)
            env = dict(os.environ)
            env["PATH"] = shim + os.pathsep + env["PATH"]
            subprocess.run(["sh", "replay_compact.sh"], cwd=target, env=env, check=True)


if __name__ == "__main__":
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable Python assertions for the archived partition verifier.")
    main()
