#!/usr/bin/env python3
"""Copy the definitions shared by the library and the independent Challenge."""

import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFS = ROOT / "CylinderPacking/Defs.lean"
CHALLENGE = ROOT / "Palomar/Challenge.lean"
BEGIN = "-- BEGIN SHARED DEFINITIONS\n"
END = "-- END SHARED DEFINITIONS\n"


def shared_span(path: Path, source: str) -> tuple[int, int]:
    if source.count(BEGIN) != 1 or source.count(END) != 1:
        raise SystemExit(f"{path.relative_to(ROOT)} must contain one pair of shared-definition markers")
    start = source.index(BEGIN)
    end = source.index(END)
    if end < start:
        raise SystemExit(f"{path.relative_to(ROOT)} has the shared-definition markers out of order")
    return start, end + len(END)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check the Challenge's copy")
    args = parser.parse_args()

    defs = DEFS.read_text()
    challenge = CHALLENGE.read_text()
    def_start, def_end = shared_span(DEFS, defs)
    challenge_start, challenge_end = shared_span(CHALLENGE, challenge)
    shared = defs[def_start:def_end]
    if challenge[challenge_start:challenge_end] == shared:
        return
    if args.check:
        raise SystemExit("Run python3 scripts/sync_challenge_defs.py to synchronize the Challenge")
    CHALLENGE.write_text(challenge[:challenge_start] + shared + challenge[challenge_end:])


if __name__ == "__main__":
    main()
