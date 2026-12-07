"""Replay the eight-axis counterexample to the proposed degree-three bound."""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from octet_kernel import clears, kernel_value, moment_size, relative

def verify():
    poses = json.loads(Path(__file__).with_name("octet-obstruction.json").read_text())["quaternions"]
    if len(poses) != 8 or any(len(q) != 4 or not any(q) or
                              any(type(x) is not int for x in q) for q in poses):
        raise ValueError("Expected eight nonzero homogeneous integer quaternions")
    edges = [relative(a,b) for a,b in combinations(poses,2)]
    squared_distances = []
    for q in edges:
        w, x, y, z = q
        den = (w*w+z*z)*(x*x+y*y)
        if den == 0:
            raise ValueError("Expected pairwise skew directions")
        squared_distances.append(Fraction(4*x*x*z*z, den))
    if min(squared_distances) <= Fraction(76549,100000)**2 or not all(map(clears, edges)):
        raise ValueError("Clearance bound failed")
    energy = 8 + 2*sum(map(kernel_value,edges))/moment_size()
    if not Fraction(11021,10000) < energy < Fraction(11022,10000):
        raise ValueError("Octet energy bound failed")
    print("All 28 clearances exceed 0.76549 and 1.1021 < S8 < 1.1022.")

if __name__ == "__main__":
    verify()
