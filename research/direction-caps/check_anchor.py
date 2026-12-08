"""Check two placements with one omitted clearance, for a fixed closest-foot anchor."""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'packing-witness'))
from verify import cross, dot, frame, squared_distance

EDGES=list(combinations(range(9),2))

def bit(i,j):
    i,j=sorted((i,j))
    return 1<<(j*(j-1)//2+i)

def embedding(source,target,perm):
    assert sorted(perm)==list(range(9))
    assert all(not (source&bit(i,j)) or target&bit(perm[i],perm[j]) for i,j in EDGES)

def check_row(row):
    lines=[frame(x) for x in row['quaternions']]
    assert len(lines)==9
    chords={e:2-2*dot(lines[e[0]][0],lines[e[1]][0]) for e in EDGES}
    anchor=min(EDGES,key=chords.get)
    bad=tuple(row['exception'])
    assert bad in EDGES and anchor!=bad
    assert all(chords[anchor]<chords[e] for e in EDGES if e!=anchor)
    assert F(769,1000)**2<chords[anchor]<1
    assert chords[bad]>1
    assert (2-F(76579,100000)**2)**2<2
    for i,j in EDGES:
        normal=cross(lines[i][1],lines[j][1])
        assert dot(normal,normal)>0
        dist=squared_distance(lines[i],lines[j])
        if (i,j)==bad: assert dist<F(61,100)**2
        else: assert dist>F(76579,100000)**2
    for s,k in ((F(1,40),6),(F(1,8),7),(F(2,7),8),(F(1,2),9)):
        # Members of one cap must all be within twice its half-angle of one another.
        t=(1-s*s)/(1+s*s)
        assert all(any(abs(dot(lines[i][1],lines[j][1]))<t for i,j in combinations(S,2))
                   for S in combinations(range(9),k))
    short=sum(bit(i,j) for i,j in EDGES if dot(lines[i][0],lines[j][0])>=F(47,100))
    inverse=sum(bit(i,j) for i,j in EDGES if squared_distance(
        lines[i],(tuple(-t for t in lines[j][0]),lines[j][1]))<F(9,16))
    template,perm=row['short_template']
    assert template==4067601152
    embedding(short,template,perm)
    template,perm=row['inverse_template']
    assert template==1933127840
    embedding(template,inverse,perm)
    return len(set(anchor).intersection(bad))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    controls=json.loads((HERE/'anchor-controls.json').read_text())
    assert sorted(check_row(row) for row in controls)==[0,1]
    print('Verified both omitted-edge types relative to a fixed unique closest-foot pair.')
