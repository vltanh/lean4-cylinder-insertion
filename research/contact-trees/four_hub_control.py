"""Certify a five-axis realization of the subdivided-tetrahedron contacts at the target."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

UNIT = 1 << 75


class Interval:
    def __init__(self, low, high=None, *, scaled=False):
        if scaled:
            self.lo, self.hi = low, high
        else:
            low, high = Q(low), Q(low if high is None else high)
            self.lo = (low.numerator*UNIT)//low.denominator
            self.hi = -((-high.numerator*UNIT)//high.denominator)

    def __add__(self, other):
        other = enclose(other)
        return Interval(self.lo+other.lo,self.hi+other.hi,scaled=True)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi,-self.lo,scaled=True)

    def __sub__(self, other):
        return self+-enclose(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        other = enclose(other)
        ends = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(ends)//UNIT,-((-max(ends))//UNIT),scaled=True)

    __rmul__ = __mul__

    def inverse(self):
        assert self.lo*self.hi>0
        return Interval(UNIT**2//self.hi,-((-UNIT**2)//self.lo),scaled=True)

    def root(self):
        assert self.lo>0
        return Interval(isqrt(self.lo*UNIT),isqrt(self.hi*UNIT)+1,scaled=True)

    def magnitude(self):
        return Q(max(-self.lo,self.hi),UNIT)


def enclose(x):
    return x if isinstance(x,Interval) else Interval(x)


class Jet:
    def __init__(self,value,derivative=(0,0,0)):
        self.v = enclose(value)
        self.d = [enclose(t) for t in derivative]

    def __add__(self,other):
        b=as_jet(other)
        return Jet(self.v+b.v,[x+y for x,y in zip(self.d,b.d)])

    __radd__=__add__

    def __neg__(self):
        return Jet(-self.v,[-t for t in self.d])

    def __sub__(self,other):
        return self+-as_jet(other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        b=as_jet(other)
        return Jet(self.v*b.v,[a*b.v+self.v*c for a,c in zip(self.d,b.d)])

    __rmul__=__mul__

    def inverse(self):
        y=self.v.inverse()
        return Jet(y,[-z*y*y for z in self.d])

    def root(self):
        y=self.v.root()
        return Jet(y,[z*(2*y).inverse() for z in self.d])


def as_jet(x):
    return x if isinstance(x,Jet) else Jet(x)


def circle(x):
    denominator=(1+x*x).inverse()
    return (1-x*x)*denominator, 2*x*denominator


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    x,y,z=a
    u,v,w=b
    return (y*w-z*v,z*u-x*w,x*v-y*u)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(c,a):
    return tuple(c*x for x in a)


def difference(a,b):
    return tuple(x-y for x,y in zip(a,b))


def anchor(R,param,side,up):
    beta,alpha=circle(param)
    k=(alpha*alpha-R*R)*(R+(R*R+alpha*alpha*(alpha*alpha-R*R)).root()).inverse()
    y=side*(1-k*k).root()
    n=(k,y,0)
    u=(-alpha*y,alpha*k,up*beta)
    return add((1,0,0),add(scale(R,n),scale(alpha*y,u))),u


def child(R,parent,angle,bearing):
    c,s=circle(angle)
    a,b=circle(bearing)
    t=c+R
    h=(1-t*t).root()
    p=(t*c-h*a*s,t*s+h*a*c,h*b)
    u=(b*s,-b*c,a)
    P,U=parent
    frame=(P,cross(U,P),U)
    def apply(x):
        return tuple(dot(row,x) for row in zip(*frame))
    return apply(p),apply(u)


def gap(X,Y,R):
    p,u=X
    q,v=Y
    normal=cross(u,v)
    product=dot(difference(p,q),normal)
    return product*product-R*R*dot(normal,normal)


def torque(X,Y):
    p,u=X
    q,v=Y
    k=dot(u,v);a=dot(p,v);b=dot(q,u)
    return difference(scale(a+k*b,u),scale(b+k*a,v))


CENTER=[Q(x,10**9) for x in
        (918441033,691371077,-1306793229,746038258,2703902528,2632148492)]
VARY=(3,4,5)


def evaluate(width):
    R=(2-as_jet(2).root()).root()
    vals=[]
    for i,c in enumerate(CENTER):
        if i in VARY:
            vals.append(Jet(Interval(c-width,c+width),[i==j for j in VARY]))
        else:
            vals.append(as_jet(c))
    F=((1,0,0),(0,0,1))
    A=anchor(R,vals[0],1,1)
    B=anchor(R,vals[1],-1,-1)
    X=child(R,A,vals[2],vals[3])
    Y=child(R,A,vals[4],vals[5])
    return (gap(B,X,R),gap(B,Y,R),gap(X,Y,R)),(F,A,B,X,Y)


def inverse_matrix(data):
    a,b,c=data
    det=dot(a,cross(b,c))
    assert det
    return [list(row) for row in zip(*[scale(1/det,v) for v in (cross(b,c),cross(c,a),cross(a,b))])]


def check():
    width=Q(1,100000)
    center,_=evaluate(0)
    field,axes=evaluate(width)
    mid=[[Q(t.lo+t.hi,2*UNIT) for t in row.d] for row in center]
    P=inverse_matrix(mid)
    for i,row in enumerate(P):
        drift=sum(enclose(w)*f.v for w,f in zip(row,center)).magnitude()
        error=sum((enclose(i==j)-sum(enclose(w)*f.d[j] for w,f in zip(row,field))).magnitude()
                  for j in range(3))
        assert drift+width*error<width
    # F(x)=x-Pg(x) maps the whole cube to itself. Brouwer supplies a zero of g.
    # Strict physical distances and the nonzero torque determinant hold throughout.
    F,A,B,X,Y=axes
    turn=dot(cross(A[1],B[1]),F[1]).v
    assert turn.lo*turn.hi>0
    for i,j in combinations(range(5),2):
        normal=cross(axes[i][1],axes[j][1])
        assert as_jet(dot(normal,normal)).v.lo>0
    for i,j in ((0,3),(0,4),(1,2)):
        assert gap(axes[i],axes[j],as_jet(Q(86,100))).v.lo>0
    z=dot(cross(torque(A,X),torque(A,Y)),F[1]).v
    assert z.lo*z.hi>0
    print('Certified seven target contacts, three other distances > 0.86, and nonzero trivalent determinant.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    check()
