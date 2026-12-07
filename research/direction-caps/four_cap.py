"""Check the four-axis snapping constants and the archived four-anchor cover."""
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "classification" / "geometry"


def covering_boxes():
    for a, b, c in combinations(range(1, 32), 3):
        points = (0, a, b, c, 32)
        if any(2*(points[j]-points[i]) + (i != 0) + (j != 4) < 8*(j-i)
               for i, j in combinations(range(5), 2)):
            continue
        gaps = (a, b-a, c-b, 32-c)
        if any(2*gaps[j] - (1 if j == 0 else 2) > 2*gaps[3]+1 for j in range(3)):
            continue
        if 2*gaps[0]-1 <= 2*gaps[2]+2:
            yield a, b, c


def decisions(filename):
    with (ROOT / filename).open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["a", "b", "c", "candidate_five_clique"]
        result = {}
        for row in reader:
            a, b, c, status = map(int, row)
            assert (a, b, c) not in result and status in (0, 1)
            result[a, b, c] = status
    return result


def main():
    s = F(1, 2_000_000_000)
    lower = F(76536, 100000)
    assert lower**2 < 2 and (2-lower**2)**2 > 2
    assert (1+250000**2)*(F(1,251000)+s)**2 < 1
    assert 6*s*s < F(3,4)  # pi/4 > 3/4
    assert lower - 7*s*s - (2+s*s/2)*251000*s > F(153,200)
    boxes = set(covering_boxes())
    coarse = decisions("quadruple96_all.csv")
    assert len(boxes) == 250 and coarse.keys() == boxes
    assert {cell for cell, status in coarse.items() if status} == {(4,8,12),(4,13,16)}
    assert decisions("quadruple128_41316.csv") == {(4,13,16): 0}
    assert decisions("quadruple192_4812.csv") == {(4,8,12): 0}
    core = (ROOT / "quadruple96_core.dat").read_text().splitlines()
    assert core[1] == "N 96 anchors 4 8 12 candidate_vertices 12960 cliques 536 core_vertices 366"
    assert core[-1] == "4,8,12,1"
    vertices = [int(row.removeprefix("v ")) for row in core[2:-1]]
    assert len(vertices) == len(set(vertices)) == 366
    assert all(0 <= vertex < 96*48*24 for vertex in vertices)
    print("Verified four-axis snapping bounds and 250 archived anchor-box decisions.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
