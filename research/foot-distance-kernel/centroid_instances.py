"""Generate an eight-axis necessity test obtained by deleting a ninth foot."""
import argparse
from itertools import combinations
from fractions import Fraction as F
import json
from pathlib import Path
import sys


def form(op, *args):
    return '(' + ' '.join((op,) + tuple(map(str, args))) + ')'


def dot(a, b):
    return form('+', *(form('*', x, y) for x, y in zip(a, b)))


def sq(a):
    return form('*', a, a)


def instance(timeout=0, centroid_cap=False, omitted_foot=False, octet_kernel=False):
    out = ['(set-logic QF_NRA)']
    if timeout:
        out.append(f'(set-option :timeout {timeout})')

    def var(name):
        out.append(f'(declare-const {name} Real)')
        return name

    def define(name, value):
        out.append(f'(define-fun {name} () Real {value})')
        return name

    def need(test):
        out.append(form('assert', test))

    D = var('d2')
    need('(and (> d2 (/ 1 2)) (< d2 1) (= (+ (* d2 d2) 2) (* 4 d2)))')
    feet, axes, moments = [], [], []
    for i in range(8):
        if not i:
            feet.append(('0','1','0')); axes.append(('0','0','1')); moments.append(('1','0','0'))
            continue
        w, x, y = (var(f'{v}{i}') for v in 'wxy')
        n = define(f'N{i}', form('+', sq(w), sq(x), sq(y), 1))
        need(form('and', form('>=', x, '(- 1)'), form('<=', x, 1), form('<=', form('*', D, n), 8)))
        # Inverse norms are uniquely determined scalar auxiliaries; they keep every equation polynomial.
        scale = var(f'invN{i}')
        need(form('=', form('*', scale, n), 1))

        def twice(a, b, sign='+'):
            return form('*', 2, form(sign, a, b))

        def diag(a, b):
            return form('-', n, form('*', 2, form('+', sq(a), sq(b))))

        def column(label, raw):
            return tuple(define(f'{label}{h}{i}', form('*', scale, entry)) for h, entry in zip('xyz',raw))

        feet.append(column('p', (twice(form('*',x,y), w, '-'), diag(x,'1'), twice(y,form('*',w,x)))))
        axes.append(column('u', (twice(x,form('*',w,y)), twice(y,form('*',w,x), '-'), diag(x,y))))
        moments.append(column('m', (diag(y,'1'), twice(form('*',x,y),w), twice(x,form('*',w,y), '-'))))

    # Relabel the seven free lines in descending foot dot with the fixed foot.
    for i in range(2,8):
        need(form('>=', feet[i-1][1], feet[i][1]))
    for i,j in combinations(range(8),2):
        pp = define(f'pp{i}_{j}', dot(feet[i],feet[j]))
        uu = define(f'uu{i}_{j}', dot(axes[i],axes[j]))
        r = define(f'r{i}_{j}', form('+',dot(moments[i],axes[j]),dot(moments[j],axes[i])))
        need(form('>=', form('*',2,form('-',1,pp)), D))
        need(form('>=', sq(r), form('*',D,form('-',1,sq(uu)))))
    B = tuple(define('B'+h, form('+', *(p[k] for p in feet))) for k,h in enumerate('xyz'))
    P = define('B2',dot(B,B))
    if octet_kernel:
        if centroid_cap or omitted_foot:
            raise ValueError('The two deletion tests may select different eight-line subsets.')
        from octet_smt import emit
        emit(out)
    else:
        need(form('>=',P,1))
    # Choose the fixed foot to maximize B·p_i among the retained axes.
    need(form('>=', form('*',8,B[1]), P))
    if centroid_cap:
        E = define('deletionRadius2',form('/',form('*',9,form('-',P,1)),7))
        for i in range(8):
            displacement = tuple(form('+',v,w) for v,w in zip(B,feet[i]))
            distance = define(f'fromCentroid2_{i}',form('-',dot(displacement,displacement),sq(dot(B,axes[i]))))
            remainder = define(f'gap{i}',form('-',D,form('+',distance,E)))
            need(form('or',form('<=',remainder,0),form('>=',form('*',4,distance,E),sq(remainder))))
    if omitted_foot:
        q = tuple(var('q'+h) for h in 'xyz')
        need(form('=',dot(q,q),1))
        total = tuple(define('S'+h,form('+',v,w)) for h,v,w in zip('xyz',B,q))
        for i in range(8):
            # The actual deleted point is a minimizer of S·p among all nine feet.
            need(form('>=',dot(total,feet[i]),dot(total,q)))
            need(form('>=',form('-',form('*',2,form('-',1,dot(q,feet[i]))),sq(dot(q,axes[i]))),D))
    out.append('(check-sat)')
    return '\n'.join(out)+'\n'


def check_control():
    directory = Path(__file__).resolve().parent
    sys.path.insert(0,str(directory.parent/'packing-witness'))
    from verify import frame, dot as inner, squared_distance
    quaternions = json.loads((directory/'one-bad-pair.json').read_text())['quaternions']
    assert len(quaternions)==9
    controls = [frame(q) for q in quaternions]
    q = tuple(F(x,29819) for x in (-9438,-26026,11079))
    assert inner(q,q)==1
    for removed in (3,8):
        kept = [f for i,f in enumerate(controls) if i!=removed]
        B = tuple(sum(p[k] for p,u in kept) for k in range(3))
        P = inner(B,B)
        clearance = min(squared_distance(a,b) for a,b in combinations(kept,2))
        # D = 2 - sqrt(2); check via monotonicity below 2.
        assert clearance>F(76537,100000)**2 and (2-F(76537,100000)**2)**2<2
        if removed==3:
            assert P<F(804,1000)
            continue
        assert P>F(1047,1000)
        total = tuple(b+a for b,a in zip(B,q))
        for p,u in kept:
            assert 2-2*inner(q,p)-inner(q,u)**2>F(7669,10000)**2
            assert inner(total,tuple(a-b for a,b in zip(p,q)))>F(1,250)
    print('Index 3 deletion has centroid squared below 0.804. Index 8 deletion has centroid squared above 1.047;')
    print('all 28 line gaps exceed 0.76537, all eight omitted-foot distances exceed 0.7669, and all deletion slacks exceed 1/250.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--centroid-cap',action='store_true',help='use eight additional necessary distances to the omitted foot')
    parser.add_argument('--omitted-foot',action='store_true',help='include one shared unit foot, without a ninth direction')
    parser.add_argument('--timeout-ms',type=int,default=0)
    parser.add_argument('--solve',action='store_true')
    parser.add_argument('--octet-kernel',action='store_true',help='test the degree-three energy instead of the centroid bound')
    parser.add_argument('--check-control',action='store_true',help='verify the rational shared-foot control')
    args = parser.parse_args()
    if args.check_control:
        check_control()
        return
    if args.timeout_ms<0:
        parser.error('timeout must be nonnegative')
    smt=instance(args.timeout_ms,args.centroid_cap,args.omitted_foot,args.octet_kernel)
    if args.solve:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'three-doublets'))
        from z3replay import solve
        print(solve(smt))
    else:
        print(smt,end='')


if __name__=='__main__':
    main()
