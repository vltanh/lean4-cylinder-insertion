"""Check the snapping constants and outsider graphs for the five-direction cap."""
from fractions import Fraction as F
from pathlib import Path
import subprocess
import tempfile

def main():
    s=F(1,250000)
    d=F(76536,100000)
    r=F(153,200)
    assert (2-d*d)**2>2 and d*d<2
    assert (F(1,41)+s)**2*1601<1
    assert d-9*s*s-(2+s*s/2)*41*s>r
    assert 8*s*s<3*(F(2,5)-F(1,4))
    # Lower sine bound and upper cosine bound by alternating Taylor series.
    t=F(241,1000)
    assert t-t**3/6>1-r
    assert (r-F(57,1000))**2>F(1,2)
    # cos(pi/8) < .925 follows by half angle from cos(pi/4)<.708.
    assert F(708,1000)**2>F(1,2)
    assert F(925,1000)**2>(1+F(708,1000))/2
    assert F(925,1000)-r<=F(160,1000)
    t=F(928,1000)
    assert 2*r-F(925,1000)>1-t*t/2+t**4/24
    source=Path(__file__).resolve().parents[2]/'classification/geometry/verify_five.cpp'
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'five'
        subprocess.run(['c++','-O3','-std=c++17','-fsanitize=undefined',
                        '-fno-sanitize-recover=all',str(source),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
        subprocess.run([exe],check=True)
    print('At most four axes fit in any direction cap of slope 1/250000 at the target clearance.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
