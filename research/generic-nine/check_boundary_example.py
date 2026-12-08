"""Check the rational class-773 example from boundary-cycles.md."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path

from genericize import cross, dot


def vector(entries, denominator):
    return tuple(Fraction(x, denominator) for x in entries)


def half_turn(v):
    return -v[0], -v[1], v[2]


def main():
    first = [
        (vector((3, 0, 4), 5), vector((48, 25, -36), 65)),
        (vector((9, 12, 20), 25), vector((-44, -267, 180), 325)),
        (vector((0, 3, 4), 5), vector((0, -4, 3), 5)),
        (vector((-12, 9, 20), 25), vector((19, -108, 60), 125)),
    ]
    frames = first + [(half_turn(u), half_turn(m)) for u, m in first]
    frames.append((vector((-4, -7, 32), 33), vector((28, 16, 7), 33)))
    for u, m in frames:
        assert (dot(u, u), dot(m, m), dot(u, m)) == (1, 1, 0)
    for i, j, k in combinations(range(9), 3):
        det = dot(frames[i][0], cross(frames[j][0], frames[k][0]))
        assert det != 0 and (k == 8 or det > 0)

    pairs = list(combinations(range(9), 2))
    negative = set()
    for i, j in pairs:
        u, m = frames[i]
        v, n = frames[j]
        w = dot(u, n) + dot(v, m)
        assert w != 0
        if w < 0:
            negative.add((i, j))
    assert negative == {(0, 3), (0, 4), (0, 5), (0, 6), (0, 8),
                        (1, 4), (2, 4), (4, 7), (4, 8), (5, 8)}
    switched = negative ^ {edge for edge in pairs if 5 in edge}
    order = (1, 2, 7, 3, 6, 8, 0, 4, 5)
    mask = sum(1 << (j*(j-1)//2 + i) for i, j in pairs
               if tuple(sorted((order[i], order[j]))) in switched)
    table = Path(__file__).resolve().parents[2] / "classification/chirality/mirror-classes.txt"
    assert mask == 42899079168 == int(table.read_text().splitlines()[773])
    print("Verified the convex eight-cycle, all 84 determinants, all 36 pair signs, and class 773.")


if __name__ == "__main__":
    main()
