"""Certify two-cluster exclusions by rotating one cluster about the common normal."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from check import CLEAR, SCALE, check_pi, sin_million


def gap_lower(L,P,Q):
    upper=max((x*x+y*y-L*L)/(2*x*y) for x,y in product((1,P),(1,Q)))
    # Binary search among multiples of 1/20 degree.
    lo,hi=0,1800
    while lo+1<hi:
        mid=(lo+hi)//2
        if F(sin_million(90-F(mid,20))-3,SCALE)>upper: lo=mid
        else: hi=mid
    return lo


def replay(s,fixed_a,fixed_b):
    rho=1+s*s/2
    sinrho=F(4472,10000)  # lower bound on sin(arctan(1/2))
    assert sinrho**2<F(1,5) and F(185,100)**2>4-CLEAR**2
    gaps={}
    for i,j in product(range(4),repeat=2):
        # Types 0,1 are in the first cluster, and 2,3 in the second.
        # Even types are exactly on their cluster center.
        k=(i%2)+(j%2)
        L=CLEAR
        if i//2!=j//2 and k:
            if k==1:
                chi=s/(F(4,5)-3*s)
            else:
                chi=s/(sinrho-2*s)
            assert 0<chi<1
            L=CLEAR*(1-chi**2)-F(185,100)*chi-k*s*s
        gaps[i,j]=gap_lower(L,(rho if i%2 else 1),(rho if j%2 else 1))
    @lru_cache(None)
    def complete(start,end,counts):
        if not sum(counts): return gaps[end,start]
        return min(gaps[end,j]+complete(start,j,tuple(c-int(k==j)for k,c in enumerate(counts)))
                   for j,cj in enumerate(counts) if cj)
    w=9-fixed_a-fixed_b
    results=[]
    for n in range(w+1):
        counts=(fixed_a,n,fixed_b,w-n)
        start=next(j for j,c in enumerate(counts) if c)
        rem=tuple(c-int(j==start)for j,c in enumerate(counts))
        results.append(complete(start,start,rem))
    low=min(results)
    assert low>360*20,(s,fixed_a,fixed_b,F(low,20))
    return F(low,20)


def anchor_escape():
    a=F(7653,10000)
    upper_tan_sq=3*(1-a*a)/(1+a*a/2)**2
    si=F(sin_million(F('40.8'))-3,SCALE)
    co=F(sin_million(F('49.2'))+3,SCALE)
    assert upper_tan_sq<(si/co)**2
    def sec(deg):
        return F(SCALE,sin_million(90-deg)-3)
    for k,t in [(2,7),(3,8),(4,9)]:
        r=sec(F('20.4'))
        R=sec(F('20.4')+t)
        ss,sl,ll=[gap_lower(a,P,Q) for P,Q in ((r,r),(r,R),(R,R))]
        total=min((k-j)*ss+2*j*sl+(9-k-j)*ll for j in range(1,min(k,9-k)+1))
        assert total>20*360,(k,t,F(total,20))
        print(f'{k} axes on the two anchor directions force a third direction more than {t} degrees from both; total >= {F(total,20)} degrees')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    check_pi()
    anchor_escape()
    for a,b,s in [(0,0,F(1,52)),(2,1,F(1,42)),(2,2,F(1,36))]:
        print(f'{a}+{b} fixed axes, slope {s}, total angular gap >= {replay(s,a,b)} degrees')
