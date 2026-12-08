"""Decide exact extension from retained rational tangent lines and a fixed rational foot."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys

DIRECTORY = Path(__file__).resolve().parent
sys.path.insert(0, str(DIRECTORY.parent/'packing-witness'))
from verify import cross, dot, frame, squared_distance


def sign(x):
    return (x>0)-(x<0)


@dataclass(frozen=True)
class Quadratic:
    """The real number a+b*sqrt(2), with rational a,b."""
    a: F
    b: F = F(0)

    def __add__(self, other):
        if not isinstance(other, Quadratic):
            other = Quadratic(other)
        return Quadratic(self.a+other.a, self.b+other.b)
    __radd__ = __add__

    def __neg__(self):
        return Quadratic(-self.a,-self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Quadratic):
            return Quadratic(self.a*other,self.b*other)
        return Quadratic(self.a*other.a+2*self.b*other.b,self.a*other.b+self.b*other.a)
    __rmul__ = __mul__

    def sign(self):
        a,b=sign(self.a),sign(self.b)
        if not a:return b
        if not b or a==b:return a
        return a*sign(self.a*self.a-2*self.b*self.b)


OCTAGONAL_SQUARED=Quadratic(F(2),F(-1))


def radical_sign(p, s, disc):
    """Sign of p+s*sqrt(disc), with parameters in Q(sqrt(2)) and disc≥0."""
    a=p.sign(); b=s.sign() if disc.sign() else 0
    if not a:return b
    if not b or a==b:return a
    return a*(p*p-s*s*disc).sign()


def direction_forms(frames, foot, D):
    assert dot(foot,foot)==1
    horizontal = next(t for e in ((1,0,0),(0,1,0),(0,0,1)) if any(t:=cross(foot,e)))
    vertical = cross(foot,horizontal)
    forms=[]
    for p,u in frames:
        delta=tuple(a-b for a,b in zip(p,foot))
        n=cross(delta,u)
        def entry(v,w):
            return dot(n,v)*dot(n,w)-D*(dot(v,w)-dot(u,v)*dot(u,w))
        forms.append((entry(horizontal,horizontal),entry(horizontal,vertical),entry(vertical,vertical)))
    return forms


def bearing(forms):
    """Return one projective bearing, represented by its defining source and root label."""
    if all(c.sign()>=0 for a,b,c in forms):
        return ('infinity',)
    for index,(a,b,c) in enumerate(forms):
        if not c.sign():
            if not b.sign():continue
            x,y=-a,2*b
            if all((u*y*y+2*v*x*y+w*x*x).sign()>=0 for u,v,w in forms):
                return (index,'linear')
            continue
        disc=b*b-a*c
        if disc.sign()<0:continue
        for side in ((1,-1) if disc.sign()>0 else (1,)):
            def feasible(triple):
                u,v,w=triple
                p=u*c*c-2*v*c*b+w*(b*b+disc)
                s=side*(2*v*c-2*w*b)
                return radical_sign(p,s,disc)>=0
            if all(feasible(triple) for triple in forms):
                return (index,'plus' if side==1 else 'minus')
    return None


def extension(frames, foot, D):
    if D.sign()<=0 or dot(foot,foot)!=1:
        raise ValueError('Supply a positive squared clearance and a unit foot.')
    if any((squared_distance(a,b)-D).sign()<0 for a,b in combinations(frames,2)):
        return None
    if any((2-2*dot(p,foot)-D).sign()<0 for p,u in frames):
        return None
    return bearing(direction_forms(frames,foot,D))


def controls():
    data=json.loads((DIRECTORY.parent/'packing-witness'/'nine-refined.json').read_text())
    good=[frame(q) for q in data['quaternions']]
    D=Quadratic(F(*data['clearance'])**2)
    # Every deletion of this actual nine-axis placement must return a witness.
    witnesses=[extension(good[:i]+good[i+1:],good[i][0],D) for i in range(9)]
    assert all(w is not None for w in witnesses) and any(w!=('infinity',) for w in witnesses)
    trial=json.loads((DIRECTORY/'one-bad-pair.json').read_text())
    kept=[frame(q) for q in trial['quaternions'][:8]]
    q=tuple(F(k,29819) for k in (-9438,-26026,11079))
    for target in (Quadratic(F(76536,100000)**2), OCTAGONAL_SQUARED):
        assert all((2-2*dot(p,q)-dot(u,q)**2-target).sign()>0 for p,u in kept)
        assert extension(kept,q,target) is None
        first,second=direction_forms(kept,q,target)[4:6]
        a,b,c=(x+2*y for x,y in zip(first,second))
        assert a.sign()<0 and (a*c-b*b).sign()>0
    # Non-strict, repeated and infinite roots, including an identically zero form.
    k=lambda a:Quadratic(F(a))
    assert bearing([(k(0),k(0),k(-1)),(k(0),k(0),k(0))])==(0,'plus')
    assert bearing([(k(-1),k(0),k(0))])==('infinity',)
    assert radical_sign(k(2),k(-1),k(4))==0
    print('Nine positive fixed-foot controls:',witnesses)
    print('No final direction at the shared-foot control at 0.76536 or the octagonal threshold.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quaternions',type=Path,help='JSON with retained integer quaternions')
    parser.add_argument('--foot',type=F,nargs=3,help='three rational coordinates')
    parser.add_argument('--drop-index',type=int,help='optional zero-based deletion from the input')
    parser.add_argument('--clearance',type=F,help='rational clearance (default is the exact octagonal threshold)')
    args=parser.parse_args()
    if args.quaternions is None and args.foot is None:
        if args.clearance is not None or args.drop_index is not None:parser.error('Supply quaternions and a foot.')
        controls();return
    if args.quaternions is None or args.foot is None:parser.error('Supply both quaternions and a foot.')
    qs=json.loads(args.quaternions.read_text())['quaternions']
    if args.drop_index is not None:
        if not 0<=args.drop_index<len(qs):parser.error('Deletion index out of range.')
        qs=qs[:args.drop_index]+qs[args.drop_index+1:]
    if args.clearance is not None and args.clearance<=0:parser.error('Clearance must be positive.')
    D=OCTAGONAL_SQUARED if args.clearance is None else Quadratic(args.clearance**2)
    result=extension([frame(q) for q in qs],tuple(args.foot),D)
    print('No extension.' if result is None else f'Feasible projective bearing: {result}')


if __name__=='__main__':main()
