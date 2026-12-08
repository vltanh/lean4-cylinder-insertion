"""Enumerate the remaining boxes for the second line of the closest-foot pair."""
import argparse
from fractions import Fraction as F
from itertools import product


def below_target_squared(num,den):
    """Compare num/den with 2-sqrt(2) using integers, retaining equality."""
    gap=2*den-num
    return gap>0 and gap*gap>2*den*den


def possible(cell,n):
    # Quaternion (1,b,c,e), with (b,c,e) in a positive closed dyadic box.
    b,c,e=cell
    b0,c0,e0=b*b,c*c,e*e
    b1,c1,e1=(b+1)**2,(c+1)**2,(e+1)**2
    one=n*n
    if 3*(b0+e0)>=one+c1 or 7*(b0+c0)>=one+e1:
        return False
    # The bounds below also apply to parallel pairs by the foot-chord formula.
    if 4*c0>3*b1 or 3*e0+2*b0>=one:
        return False
    if below_target_squared(4*b1*e1,(b1+c0)*(one+e1)):
        return False
    return not below_target_squared(4*(b1+e1),one+c0+b1+e1)


def cells(depth):
    current=[(0,0,0)]
    for k in range(1,depth+1):
        n=2**k
        current=[child for parent in current for bits in product(range(2),repeat=3)
                 if possible(child:=tuple(2*a+b for a,b in zip(parent,bits)),n)]
    return current


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--depth',type=int,default=5)
    p.add_argument('--list',action='store_true',help='emit b,c,e lower-corner numerators')
    args=p.parse_args()
    if args.depth<0:raise ValueError('Depth must be nonnegative')
    # Rational checks used in the bearing and quaternion bounds.
    a=F(7653,10000)
    h=a*a/4
    assert (F(1,2)+h)*(1+h)>(1-h)**2
    assert (F(1,2)+h)/(1-h)>F(757,1000)
    theta=F(41*314159,180*100000)
    assert 1-theta**2/2+theta**4/24<F(757,1000)
    for deg, bound in [(39, (F(13,25)+h)/(1-h)), (59, F(13,25)),
                       (38, (F(533,1000)+h)/(1-h)), (58, F(533,1000)),
                       (F(365,10), (F(27,50)+h)/(1-h)), (F(574,10), F(27,50)),
                       (36, (F(109,200)+h)/(1-h)), (57, F(109,200)),
                       (F(3542,100), (F(2197,4000)+h)/(1-h)), (F(5669,100), F(2197,4000))]:
        t=F(deg*314159,180*100000)
        assert 1-t*t/2+t**4/24-t**6/720+t**8/40320 < bound
    assert a*a>F(4,7)
    keep=cells(args.depth)
    if args.list:
        for row in keep:print(*row)
    else:
        n=2**args.depth
        print(f'{len(keep)} possible closed cubes of side 1/{n} for the second quaternion.')
        print(f'The full four-chart grid at that width has {4*(2*n)**3} cubes.')


if __name__=='__main__':
    main()
