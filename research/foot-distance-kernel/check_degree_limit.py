"""Check a rational obstruction to uniform two-point bounds for nine tangent axes."""
import argparse
from functools import cache
import json
from math import comb
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "rotation-kernel"))
import verify as rotation

if not __debug__:
    raise RuntimeError("Enable Python assertions")


@cache
def angular_powers(grid, index, sign, degree):
    tangent = sp.Rational(index, grid)
    cosine = sign * (1 - tangent**2) / (1 + tangent**2)
    sine = 2 * tangent / (1 + tangent**2)
    values = [(1, 0)]
    for _ in range(degree):
        c, s = values[-1]
        values.append((c*cosine - s*sine, s*cosine + c*sine))
    return values


@cache
def tilt(l, m, n, sine, z):
    return sp.sympify(rotation.rotated(l, m, n, sine)).subs(rotation.Z, z)


def check(data):
    degree, grid, points = data["degree"], data["grid"], data["points"]
    assert isinstance(grid, int) and isinstance(degree, int) and grid > 0 and degree > 0
    threshold = sp.Rational(383, 500)
    assert 0 < (2 - threshold**2) < 2 and (2 - threshold**2)**2 < 2
    margin = sp.Rational(data.get("margin", "0"))
    assert 0 <= margin < sp.Rational(1, 8)
    pairs = []
    for sign, i, j, w, weight in points:
        assert all(isinstance(number, int) for number in (sign, i, j, w, weight))
        assert sign in (-1, 1) and min(i, j, w) >= 0 and max(i, j, w) <= grid and weight > 0
        alpha = angular_powers(grid, i, sign, degree)
        gamma = angular_powers(grid, j, 1, degree)
        assert gamma[1][0] - alpha[1][0] >= threshold
        z = sp.Rational(2*w-grid, grid)
        if abs(z) == 1:
            z *= sp.Rational(999999, 1000000)
        assert abs(z) < 1
        pairs.append((alpha, gamma, z, weight))

    minimum = min(gamma[1][0] - alpha[1][0] for alpha, gamma, _, _ in pairs)
    mass = sum(weight for _, _, _, weight in pairs)
    blocks = 0
    for l in range(1, degree + 1):
        for parity in (0, 1):
            ms = [m for m in range(l % 2, l + 1) if m % 2 == parity]
            if not ms:
                continue
            entries = sp.zeros(len(ms))
            for i, m in enumerate(ms):
                denominator = comb(2*l, l+m)
                entries[i, i] += sp.Rational(mass * (2 if m else 1), denominator) * (sp.Rational(1, 8) - margin)
                for j, n in enumerate(ms):
                    for alpha, gamma, z, weight in pairs:
                        value = alpha[m][0] * gamma[n][0] * tilt(l, m, n, l % 2, z)
                        if m and n:
                            value -= alpha[m][1] * gamma[n][1] * tilt(l, m, n, 1-l % 2, z)
                        entries[i, j] += weight * value / denominator
            # Positive scaling by 2*mass leaves the principal-minor signs unchanged.
            moment = entries + entries.T
            for size in range(1, len(ms) + 1):
                assert moment[:size, :size].det() > 0, (l, parity, size)
            blocks += 1
    print(f"{len(points)} admissible pairs, mass {mass}, {blocks} positive-definite blocks, "
          f"degrees 1 through {degree}, minimum clearance {minimum}, normalized margin {margin}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", nargs="?", type=Path,
                        default=Path(__file__).with_name("degree-limit12.json"))
    check(json.loads(parser.parse_args().certificate.read_text()))
