"""Check uniform margins in the fixed parallel-triple reduction."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from hashlib import sha256
import csv
from io import StringIO
from zipfile import ZipFile
import argparse

def atan_bounds(x):
    x = Q(x)
    a = sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(16))
    return a, a+x**33/33

a,b=atan_bounds(Q(1,5))
c,d=atan_bounds(Q(1,239))
P=16*a-4*d
assert 0 < 16*b-4*c-P < Q(1,10**20)

def cosrad(x):
    """Enclose cos(x), pi error included when x was computed with P."""
    x=Q(x)
    assert abs(x)<4
    y=sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(14))
    e=abs(x)**28/factorial(28)+Q(1,10**18)
    return y-e,y+e

def co(degrees):return cosrad(P*degrees/180)
def si(degrees):return co(90-Q(degrees))
def hard_bounds():
    s=Q(1,10**16);r=Q(765361,10**6);dlo=Q(765366,10**6);dhi=Q(765367,10**6);tau=Q(153,200)
    assert (2-dlo*dlo)**2>2>(2-dhi*dhi)**2 and dhi<1
    assert (1+2_000_000_000**2)*(Q(1,2_100_000_000)+s)**2<1
    assert dlo-5*s*s-(2+s*s/2)*2_100_000_000*s>r
    assert 4*s*s<P*(Q(2,3)-Q(1,4))
    assert 6*(dhi-r)<P/4 and r-6*(dhi-r)>tau
    # The triple's projected-sign and one-isolate lemmas.
    assert r>Q(3,4) and 4*r*r>2 and si(49)[1]<r
    assert co(38)[1]*si(76)[1]<tau and co(104)[1]<r-1
    assert co(76)[0]>1-r and si(Q(99,2))[1]<r
    assert cosrad(P/2-Q(870,1000))[1]<r
    assert cosrad(Q(1020,1000))[1]<2*r-1
    assert (r-Q(120,1000))**2>1-r*r
    assert cosrad(Q(1333,1000))[0]>1-r
    assert cosrad(Q(1452,1000))[1]<Q(120,1000)
    # Bounds for splitters and the permitted location of the third vertical foot.
    assert co(Q(21*180,64))[1]<2*r-1
    assert co(Q(54*180,128))[0]>1-r
    assert co(Q(72*180,128))[1]<r-co(Q(45,2))[1]
    assert si(Q(17*180,64))[1]<r
    # The two large gaps in the segregated normalization cannot hold six outsiders.
    cr=r+co(82)[0]
    assert cr>co(26)[1] and 3*(1-cr*cr)<r*r
    # Compact interval, stationary signs and the final covering azimuth.
    assert co(45)[1]<r and co(Q(135,2))[0]>1-r
    assert r/2<co(Q(105,2))[0]
    assert 1-r<co(Q(585,8))[0]  # 360 - 286.875 = 73.125
    assert Q(76536,100000)<r<Q(76537,100000)
    print("Verified angle bounds and slope 10^-16 snapping at clearance 765361/1000000.")

def archive(file):
    assert sha256(file.read_bytes()).hexdigest()=="ca54e2c85ac6b61a4b694753d11340469e4bf4290969fde75241c8eda5402939"
    names="contact strongcontact markcontact quickcontact extreme group3 compact_sparse sparse_plain".split()
    with ZipFile(file) as z:
        for name in names:
            src=z.read(name+".cpp").decode()
            assert "dlo=76536*Q/100000,dhi=(76537*Q+99999)/100000" in src
            assert "c0.h+dhi" in src and "cw.h+dhi" in src and "cb.l-dhi" in src
        assert "for i in 40 41 42 43 44 45 46 47 48 49 50;" in z.read("replay_compact.sh").decode()
        terminal = [f for f in z.namelist() if "/terminal/part_" in f and f.endswith(".dat")]
        assert len(terminal) == 222
        groups = {"40", "41", "42-43", "44-45", "46", "47", "48", "49", "50"}
        assert {f.split("/")[2] for f in terminal} == groups
        count = 0
        for group in sorted(groups):
            base = f"evidence/sectors/{group}/"
            rows = list(csv.DictReader(StringIO(z.read(base+"chunks.csv").decode())))
            for i,row in enumerate(rows):
                assert int(row["part"]) == i
                p = z.read(base+f"terminal/part_{i:03d}.dat")
                assert sha256(p).hexdigest() == row["terminal_sha256"]
                assert int(row["terminal_pairs"]) == 0 and p.splitlines()[-1] == b"end 0 0"
            count += len(rows)
        assert count == len(terminal)
        for stem in ["st128_2_same","st128_2_different","mk128_1_same",
                     "qc128_1_different","ex256_0_stat"]:
            assert z.read("evidence/"+stem+".dat").splitlines()[-1] == b"end 0 0"
    print("Verified the source archive, contact bands, five terminal cores and 222 terminal chunks.")

if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions.")
    ap=argparse.ArgumentParser();ap.add_argument("--archive",type=Path);args=ap.parse_args()
    hard_bounds()
    if args.archive:archive(args.archive)
