"""Replay cone occupancy bounds and short-foot graph corollaries with exact arithmetic."""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt

SCALE=10**6
PI=Q(355,113)
CLEAR=Q(7653,10000)

def arctan_bounds(x):
    v=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(10))
    return v,v+x**21/21

def check_pi():
    a,b=arctan_bounds(Q(1,5))
    c,d=arctan_bounds(Q(1,239))
    # Machin's identity gives pi=16 arctan(1/5)-4 arctan(1/239).
    assert PI-Q(1,10**6)<16*a-4*d<16*b-4*c<PI

@lru_cache(maxsize=None)
def sin_million(deg):
    deg=Q(deg)%360
    if deg>180: return -sin_million(deg-180)
    if deg>90: return sin_million(180-deg)
    x=PI*deg/180
    f=sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(10))
    assert x**21/factorial(21)<Q(1,10**10)
    return round(SCALE*f)

def min_gap(R,S,gap):
    # The upper cosine bound on a radius rectangle occurs at a corner.
    lower_cos=Q(sin_million(90-Q(gap))-3,SCALE)
    return all((x*x+y*y-CLEAR*CLEAR)/(2*x*y)<lower_cos
               for x in (1,R) for y in (1,S))

def can_fit(nodes,k,jump,turn):
    if len(nodes)<k: return False
    doubles=nodes+[x+turn for x in nodes]
    follow=[bisect_left(doubles,x+jump) for x in doubles]
    for idx,start in enumerate(nodes):
        j=idx
        for _ in range(k-1):
            j=follow[j]
            if j==len(doubles): break
        if j<len(doubles) and doubles[j]<=start+turn-jump: return True
    return False

# k, tangent of inner angle, upper bound on (inner section radius - 1)
# in millionths, steps of 1/40 in outer cos(b), grid cells per degree,
# lower angle bounds for consecutive small/small, mixed, and large/large.
SPECS=[
    (6,Q(1,40),400,32,4,(Q('44.9'),Q('37.7'),Q('35.6'))),
    (7,Q(1,8),8000,30,2,(Q('44.5'),Q('34.5'),Q(33))),
    (8,Q(2,7),40100,28,2,(Q(43),Q('30.5'),Q('30.5'))),
]

def cap_replay(spec):
    k,s,e,zmax,div,(ss,sl,ll)=spec
    turn=360*div
    c=Q(zmax,40)
    r=1+Q(e,SCALE)
    R=1/c
    assert 1+s*s<=r*r
    assert min_gap(r,r,ss) and min_gap(r,R,sl) and min_gap(R,R,ll)
    for runs in range(1,min(k,9-k)+1):
        assert (k-runs)*ss+2*runs*sl+(9-k-runs)*ll>360
    # Each bin of width 1/div degree extends half that angle from its center.
    err=4400 if div==2 else 2200
    assert Q(err,SCALE)>PI/(360*div)+Q(3,SCALE)
    sin=[sin_million(Q(i,div)) for i in range(turn)]
    cos=sin[turn//4:]+sin[:turn//4]
    jump=int(div*ss-1)+1
    count=0
    for iz in range(zmax):
        z=Q(iz+1,40)
        hsq=s*s/(1-(1+s*s)*z*z)
        m=isqrt((10**6*hsq.numerator)//hsq.denominator)+1
        assert (Q(m,1000))**2>=hsq>0
        z80=2*iz+1
        for t in range(90*div+1):
            allowed=[]
            for i in range(turn):
                x=abs(sin[i]-sin[t])+2*err+e
                # Upper bound for 80*SCALE*|rho*cos(b)*cos(theta)-cos(t)|.
                y=abs(z80*cos[i]-80*cos[t])+SCALE+(80+2*zmax)*err+2*zmax*e
                # Maximize (x+h*y/80)/sqrt(1+h*h) for 0<=h<=m/1000.
                if 1000*y<=80*m*x:
                    possible=(80*x)**2+y*y>=(80*765300)**2
                else:
                    possible=(80000*x+m*y)**2>=(10**6+m*m)*(80*765300)**2
                if possible: allowed.append(i)
            assert not can_fit(allowed,k,jump,turn),(k,t,iz)
            count+=1
    return count

def short_path(k,r,a,s,epsilon):
    # Epsilon bounds sin of the angle between the separator and the chord.
    assert 1-(a/r)**2<epsilon**2
    den=(1-epsilon**2-r**2/4)**2-epsilon**2*r**2
    assert den>0 and 1-epsilon**2-r**2/4>0
    # Upper bound for the squared sine of the angle between two axis directions.
    w=r**2*(1-r**2/4)*epsilon**2/den
    # arcsin(sqrt(w)) <= sqrt(w/(1-w)), arctan(s) >= s - s^3/3.
    assert (Q(k-1,2)**2)*w/(1-w)<(s-s**3/3)**2

def geometry():
    # One elementary annulus test excludes nine axes in a cap of slope 1/2.
    assert min_gap(Q(11181,10000),Q(11181,10000),40)
    assert Q(5,4)<Q(11181,10000)**2
    assert (1-Q('0.76536')**2/2)**2>Q(1,2)  # 0.76536 < target.
    short_path(6,Q('.76541'),Q('.76536'),Q(1,40),Q('.01144'))
    short_path(7,Q('.7662'),CLEAR,Q(1,8),Q('.04846'))
    r=Q('.7686')
    short_path(8,r,CLEAR,Q(2,7),Q('.0926'))
    # Uniform degree and winding tests through the largest chord cutoff.
    min_sin=Q('.70')
    assert CLEAR**2*(1-CLEAR**2/4)>min_sin**2
    assert (r*r-CLEAR**2)/(min_sin**2)<Q(11,100)**2
    assert Q(2,5)-Q(2,5)**3/6>r/2  # each angular edge length < 4/5
    dc=(r*r-CLEAR**2)/2
    assert dc+dc/min_sin+Q(22,100)<CLEAR  # two outgoing bearings on same side
    # For a cycle of order <=7 the maximum mean cyclic distance is 12/7.
    assert all(sum(min(i,k-i) for i in range(k))*7<=12*k for k in range(3,8))
    assert 1-(Q(22,100)*Q(12,7))**2>Q(92,100)**2
    assert 7*Q(4,5)/Q(92,100)<2*(PI-Q(1,10**6))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    check_pi()
    geometry()
    for spec in SPECS:
        count=cap_replay(spec)
        print(f'{spec[0]} axes excluded at slope {spec[1]}, {count} angular boxes',flush=True)
    print('Short-chord component bounds verified at 0.76541, 0.7662 and 0.7686.')
