"""Bound every possible ninth line near an eight-line control, including parallel extensions."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

GRID = 1 << 22
FRAME_GRID = 1 << 20
# 0.76536 is strictly below the insertion clearance.
CLEAR_NUM, CLEAR_DEN = 9567, 12500


def relative(p, q):
    a,b,c,d=p
    w,x,y,z=q
    return (a*w+b*x+c*y+d*z, a*x-b*w-c*z+d*y,
            a*y+b*z-c*w-d*x, a*z-b*y+c*x-d*w)


def interval_frame(q, error):
    n=max(map(abs,q))
    return tuple((FRAME_GRID*x//n-error, -((-FRAME_GRID*x)//n)+error) for x in q)


def neg(a):
    return (-a[1],-a[0])


def relative_rows(frame):
    a,b,c,d=frame
    return ((a,b,c,d), (neg(b),a,d,neg(c)),
            (neg(c),neg(d),a,b), (neg(d),c,neg(b),a))


def coordinate(row, box):
    lo,hi = row[-1][0]*GRID, row[-1][1]*GRID
    for (a,b),(c,d) in zip(row[:3],box):
        products=(a*c,b*c,a*d,b*d)
        lo+=min(products);hi+=max(products)
    return (0 if lo<=0<=hi else min(lo*lo,hi*hi), max(lo*lo,hi*hi))


def obstructs(rows,box):
    (w,W),(x,X),(y,Y),(z,Z)=(coordinate(row,box) for row in rows)
    A=CLEAR_NUM**2;B=CLEAR_DEN**2
    # foot chord squared = 4(X+Z)/(W+Y+X+Z) in squared coordinates.
    if (4*B-A)*(X+Z)<A*(w+y):
        return True
    # Both factors in the skew distance are monotone in their squared entries.
    if (w+z)==0 or (x+y)==0:return False
    return 4*B*Z*X<A*(w+Z)*(X+y)


def cover(raw,error):
    frames=[relative(raw[0],q) for q in raw]
    anchor=((FRAME_GRID,FRAME_GRID),(0,0),(0,0),(0,0))
    rows=[relative_rows(anchor),*(relative_rows(interval_frame(q,error)) for q in frames[1:])]
    initial=((-4*GRID,4*GRID),(-GRID,GRID),(-4*GRID,4*GRID))
    stack=[(initial,0)];visited=0;deepest=0
    while stack:
        box,depth=stack.pop();visited+=1;deepest=max(deepest,depth)
        if any(obstructs(frame,box) for frame in rows):continue
        k=max(range(3),key=lambda i:box[i][1]-box[i][0])
        lo,hi=box[k]
        mid=(lo+hi)//2
        if lo==mid:
            raise ValueError(f'Unresolved box {box}, depth {depth}, visited {visited}')
        for side in ((lo,mid),(mid,hi)):
            stack.append((box[:k]+(side,)+box[k+1:],depth+1))
    return visited,deepest



def check_control(raw):
    failures = []
    feet = []
    for a,b,c,d in raw:
        norm=a*a+b*b+c*c+d*d
        feet.append(tuple(Fraction(t,norm) for t in (2*(b*c-a*d),norm-2*(b*b+d*d),2*(c*d+a*b))))
    for i,j in combinations(range(len(raw)),2):
        w,x,y,z=relative(raw[i],raw[j])
        den=(w*w+z*z)*(x*x+y*y)
        assert den>0
        squared=Fraction(4*x*x*z*z,den)
        if squared < 2 and (2-squared)**2>2:
            failures.append((i,j))
        else:
            assert squared>Fraction(7653799,10**7)**2
    assert failures==[(3,8)]
    sums=list(map(sum,zip(*feet[:8])))
    assert sum(x*x for x in sums)>Fraction(1047,1000)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    raw=json.loads(Path(__file__).with_name("one-bad-pair.json").read_text())["quaternions"]
    assert len(raw)==9 and all(len(q)==4 and any(q) and all(type(x) is int for x in q) for q in raw)
    assert (2*CLEAR_DEN**2-CLEAR_NUM**2)**2>2*CLEAR_DEN**4
    check_control(raw)
    for omitted,radius in ((3,4096),(8,16384)):
        eight=[q for i,q in enumerate(raw) if i!=omitted]
        boxes,depth=cover(eight,radius)
        print(f"Deleted line {omitted}: all extensions excluded, frame radius "
              f"{Fraction(radius,FRAME_GRID)}, {boxes} boxes, depth {depth}.")


if __name__=="__main__":
    main()
