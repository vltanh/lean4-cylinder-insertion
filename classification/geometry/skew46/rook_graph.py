"""Check the grid description of class 46 and its induced action on determinant signs."""
import itertools
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MASKS = HERE.parents[1] / "chirality" / "mirror-classes.txt"
GRID = ((0, 8, 3), (7, 1, 4), (5, 2, 6))
SQUARES = list(itertools.product(range(3), repeat=2))
mask = int(MASKS.read_text().splitlines()[46])
coordinates = {GRID[r][c]: (r,c) for r,c in SQUARES}
for i,j in itertools.combinations(range(9), 2):
    a,b = coordinates[i]
    x,y = coordinates[j]
    assert ((mask >> (j*(j-1)//2+i)) & 1) == (a == x or b == y)

# Independent characterization of grid permutations. The mod-3 map
# (r,c) -> (r+c,r-c) interchanges edges and nonedges.
group = set()
perms = list(itertools.permutations(range(3)))
for rows, cols, transpose, mirror in itertools.product(perms, perms, range(2), range(2)):
    mapping = [None]*9
    for r,c in SQUARES:
        x,y = ((r+c)%3,(r-c)%3) if mirror else (r,c)
        x,y = (y,x) if transpose else (x,y)
        mapping[GRID[r][c]] = GRID[rows[x]][cols[y]]
    group.add((tuple(mapping),mirror))
assert len(group) == 144

tri = sorted(itertools.combinations(range(9), 3), key=lambda t: sum(1 << v for v in t))
with tempfile.TemporaryDirectory() as temp:
    exe = Path(temp) / "symmetries"
    subprocess.run(["g++", "-O3", "-std=c++17", str(HERE/"symmetries.cpp"), "-o", str(exe)], check=True)
    records = subprocess.check_output([str(exe), str(MASKS)], text=True).splitlines()
    assert len(records) == 144
    for line in records:
        data = list(map(int, line.split()))
        _, mirror = data[:2]
        perm, flips, images = data[2:11], data[11:20], data[20:]
        group.remove((tuple(perm),mirror))
        assert flips == [0]*9
        result = []
        for triple in tri:
            image = [perm[i] for i in triple]
            parity = sum(u>v for u,v in itertools.combinations(image,2)) % 2
            result.append(2*tri.index(tuple(sorted(image))) + parity)
        # A spatial reflection reverses every determinant, which cancels in
        # the orientation word normalized against its first triple.
        assert images == result
assert not group
print("Verified the 3-by-3 rook graph, 72 automorphisms, 72 complements, and all triple actions.")
