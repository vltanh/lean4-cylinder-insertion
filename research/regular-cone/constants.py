"""Enclose all phases and rays for the nonagon compatibility graph."""
from fractions import Fraction
from pathlib import Path
import sys

RESEARCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESEARCH / "skew874-subsets"))
sys.path.insert(0, str(RESEARCH / "direction-belt"))
import belt_constants as belt
import check_regular_cone as cone

SCALE = 10**6


def rescale(interval, original):
    low, high = interval
    return low*SCALE//original, -(-high*SCALE//original)


def sine(angle):
    angle %= 360 * belt.GRID
    sign = 1
    if angle > 180*belt.GRID:
        sign = -1
        angle -= 180*belt.GRID
    angle = min(angle, 180*belt.GRID-angle)
    low, high = rescale(belt.sine(angle), belt.SCALE)
    return (low, high) if sign > 0 else (-high, -low)


def generate(phases, slabs, error, threshold, stop):
    if phases % 2 or 360*belt.GRID % phases or not 0 <= error < 10:
        raise ValueError("Unsupported phase grid or azimuth error")
    if not 1 <= stop <= slabs:
        raise ValueError("Invalid inclination range")
    print(phases, stop, SCALE, threshold.numerator, threshold.denominator)
    for i in range(phases):
        angle = 360*belt.GRID*i//phases
        print(*sine(angle+90*belt.GRID), *sine(angle))
    tangent = [(cone.tangent_bounds(20*d-error)[0],
                cone.tangent_bounds(20*d+error)[1]) for d in range(1, 5)]
    for k in range(stop):
        for low, high in tangent:
            a0, b0 = cone.normal_at(k*low/slabs)
            a1, b1 = cone.normal_at((k+1)*high/slabs)
            print(*rescale((a1[0], a0[1]), cone.SCALE),
                  *rescale((b0[0], b1[1]), cone.SCALE))


if __name__ == "__main__":
    if (belt.sine(20*belt.GRID)[1]*1000 >= 343*belt.SCALE
            or belt.cosine(40*belt.GRID)[1]*128 >= 118*belt.SCALE
            or belt.sine(16*belt.GRID)[0]*4 <= belt.SCALE):
        raise ArithmeticError("Insufficient trigonometric margin")
    phases, slabs, error = map(int, sys.argv[1:4])
    generate(phases, slabs, error, Fraction(sys.argv[4]),
             int(sys.argv[5]) if len(sys.argv) > 5 else slabs)
