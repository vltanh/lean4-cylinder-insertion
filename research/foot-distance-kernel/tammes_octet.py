"""Exclude tangent lines at eight feet near the optimal Tammes square antiprism."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'foot-hulls'))
from bearings import exclude, frame


# Each quaternion gives a rational tangency foot and a basis for all bearings.
FRAMES = [
    (-3496, 3496, 6146, 6146), (-6818, -1874, 6818, 1874),
    (6146, 6146, -3496, 3496), (1874, 6818, 1874, 6818),
    (7016, -4341, -5582, -878), (-5582, -878, 7016, -4341),
    (878, 5582, -4341, 7016), (-4341, 7016, 878, 5582),
]


def check_centers():
    # The two squares have heights ±sqrt(s) and horizontal radii sqrt(1-s).
    # The lower square is rotated through 45 degrees around their common axis.
    lo, hi = F(1414213562, 10**9), F(1414213563, 10**9)
    assert 0 < lo < hi and lo**2 < 2 < hi**2
    s0, s1 = (2*lo - 1)/7, (2*hi - 1)/7
    squares = {'r': (1-s1, 1-s0), 'h': ((1-s1)/2, (1-s0)/2), 'z': (s0, s1)}
    top = [('r', '0'), ('0', 'r'), ('-r', '0'), ('0', '-r')]
    bottom = [('h', 'h'), ('-h', 'h'), ('-h', '-h'), ('h', '-h')]
    vertices = [(x,y,'z') for x,y in top] + [(x,y,'-z') for x,y in bottom]
    error = F(1, 10000)
    for quat, vertex in zip(FRAMES, vertices):
        norm, foot, _, _ = frame(quat)
        for entry, label in zip(foot, vertex):
            value = F(entry, norm)
            if label == '0':
                assert abs(value) < error
                continue
            if label.startswith('-'):
                value = -value
                label = label[1:]
            low, high = squares[label]
            assert value > error and (value-error)**2 < low <= high < (value+error)**2
    # A coordinate error below 1/10000 gives chord error below 1/5000.
    assert 3*error**2 < F(1, 5000)**2
    assert F(3, 625) + F(1, 5000) == F(1, 200)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check_centers()
    excluded, tests = exclude(FRAMES, F(7653, 10000), F(1, 200), 8)
    if not excluded:
        raise ValueError('Unresolved bearing tuple')
    print(f'Excluded the Tammes octet at chord radius 3/625 and clearance 7653/10000 '
          f'using {tests} pair-box tests.')


if __name__ == '__main__':
    main()
