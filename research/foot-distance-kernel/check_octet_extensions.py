"""Exclude a ninth tangent axis near each rational octet by integer intervals."""
import json
from fractions import Fraction
from pathlib import Path

from check_frame_moments import relative

HERE = Path(__file__).resolve().parent
SCALE = 5000
DEPTH_LIMIT = 36


def excludes_pose(poses, clearance):
    unit = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    matrices = [list(zip(*(relative(p, e) for e in unit))) for p in poses]
    numerator = clearance.numerator**2
    denominator = clearance.denominator**2
    count = 0
    for chart in range(4):
        columns = [chart] + [i for i in range(4) if i != chart]
        retained = []
        for p, matrix in zip(poses, matrices):
            rows = [tuple(row[i] for i in columns) for row in matrix]
            retained.append((rows, 4*max(map(abs, p))))
        # Centers and half-widths use a common positive denominator.
        stack = [(0, (0,0,0), (1,1,1), 1)]
        while stack:
            depth, center, width, scale = stack.pop()
            count += 1
            blocked = False
            for rows, uncertainty in retained:
                lower, upper = [], []
                for a,b,c,d in rows:
                    z = abs(a*scale + b*center[0] + c*center[1] + d*center[2])
                    radius = abs(b)*width[0] + abs(c)*width[1] + abs(d)*width[2]
                    lower.append(max(0,(z-radius)*SCALE-uncertainty*scale)**2)
                    upper.append(((z+radius)*SCALE+uncertainty*scale)**2)
                if (4*denominator*upper[1]*upper[3] <
                        numerator*(lower[0]+lower[3])*(lower[1]+lower[2]) or
                        (4*denominator-numerator)*(upper[1]+upper[3]) <
                        numerator*(lower[0]+lower[2])):
                    blocked = True
                    break
            if blocked:
                continue
            if depth >= DEPTH_LIMIT:
                raise ValueError(f"Unresolved box in chart {chart}")
            direction = depth % 3
            new_width = tuple(v if j == direction else 2*v for j,v in enumerate(width))
            for sign in (-1,1):
                child = [2*v for v in center]
                child[direction] += sign*width[direction]
                stack.append((depth+1, child, new_width, 2*scale))
    return count


if __name__ == "__main__":
    poses = json.loads((HERE/"octet-obstruction.json").read_text())["quaternions"]
    print("Degree-three control,", excludes_pose(poses,Fraction(3,4)), "boxes")
    atoms = json.loads((HERE/"degree32-octets.json").read_text())["atoms"]
    counts = [excludes_pose([(1,0,0,0), *atom[:-1]],Fraction(7653,10000)) for atom in atoms]
    print("Degree-32 octet neighborhoods,", counts, "boxes")
