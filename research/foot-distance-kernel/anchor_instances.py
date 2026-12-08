"""Produce an exact real-algebraic extension problem for one closest-pair cube."""
import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
from anchor_cells import cells
from foot_caps import add_cap_constraints


def rational(x):
    x=Fraction(x)
    return str(x.numerator) if x.denominator==1 else f'(/ {x.numerator} {x.denominator})'


def product(a,b):
    return f'(* {a} {b})'


def dot(u,v):
    return '(+ '+' '.join(product(a,b) for a,b in zip(u,v))+')'


def instance(cube,depth,timeout=0,cap_cuts=False,projective=False,eliminate_bearing=False):
    out=['(set-logic QF_NRA)']
    if timeout:out.append(f'(set-option :timeout {timeout})')
    def var(s):
        out.append(f'(declare-const {s} Real)')
        return s
    def define(s,v):
        out.append(f'(define-fun {s} () Real {v})')
        return s
    def need(x):out.append(f'(assert {x})')
    target=var('d2')
    need('(and (< (/ 1 2) d2) (< d2 1) (= (+ (* d2 d2) 2) (* 4 d2)))')
    closest=var('cmax')
    need('(< (/ 27 50) cmax)')
    feet=[];dirs=[];mom=[];norms=[]
    explicit = 8 if eliminate_bearing else 9
    for i in range(explicit):
        if i==0:w,x,y,z=('1','0','0','0')
        elif i==1 and cube is None:
            w='1'
            x,t,z=[var(name) for name in ('b','t','e')]
            y=define('c','(* b t)')
            need('(and (>= b 0) (>= t 0) (>= e 0))')
            need('(<= (* d2 (+ 1 (* t t)) (+ 1 (* e e))) (* 4 e e))')
            need('(< (* b b (- 77 (* 23 t t))) (- 23 (* 77 e e)))')
            need('(< (* 77 e e) 23)')
        elif i==1:
            w='1';x,y,z=[var(s) for s in ('b','c','e')]
            for s,a in zip((x,y,z),cube):
                lo,hi=(rational(Fraction(t,2**depth)) for t in (a,a+1))
                need(f'(and (<= {lo} {s}) (<= {s} {hi}))')
        elif projective:
            w,x,y = [var(f'{s}{i}') for s in 'wxy']
            z = '1'
            need(f'(and (<= (- 1) {x}) (<= {x} 1))')
        else:w,x,y,z=[var(f'{s}{i}') for s in 'wxyz']
        q=[w,x,y,z]
        n=define(f'N{i}',dot(q,q));norms.append(n)
        if i>=2 and projective:
            need(f'(<= (* {target} {n}) 8)')
            need(f'(<= (* (- 1 cmax) {n}) 4)')
        elif i>=2:
            need(f'(= {n} 1)')
            need(f'(and (>= {w} 0) (>= (+ (* {w} {w}) (* {x} {x})) (/ 1 2)))')
        def component(s,raw):return define(f'{s}{i}',raw)
        def twice(a,b,c,d,op):return f'(* 2 ({op} (* {a} {b}) (* {c} {d})))'
        def diag(a,b):return f'(- {n} (* 2 (+ (* {a} {a}) (* {b} {b}))))'
        feet.append([component('px',twice(x,y,w,z,'-')),component('py',diag(x,z)),
                     component('pz',twice(y,z,w,x,'+'))])
        dirs.append([component('ux',twice(x,z,w,y,'+')),component('uy',twice(y,z,w,x,'-')),
                     component('uz',diag(x,y))])
        mom.append([component('mx',diag(y,z)),component('my',twice(x,y,w,z,'+')),
                    component('mz',twice(x,z,w,y,'-'))])
    need('(= (* cmax N1) py1)')
    # All closed dyadic boxes at e >= 1/2 are excluded in root_ledger.py.
    need('(=> (= (+ (* d2 d2) 2) (* 4 d2)) (< (* 2 e) 1))')
    # The seven-outsider moments exclude full cubes or a recorded range of closest-foot dots.
    # The octagonal guard preserves lower-clearance controls in the same chart.
    moment_dir = Path(__file__).resolve().parent / 'anchored-moment'
    for certificate in sorted([*moment_dir.glob('cube-*.json'), *moment_dir.glob('portion-*.json'),
                               *moment_dir.glob('subcell-*.json')]):
        record = json.loads(certificate.read_text())
        corner = record['cube']
        grid = 2**record.get('depth', 3)
        bounds = []
        for coordinate, index in zip(('b', 'c', 'e'), corner):
            low, high = rational(Fraction(index,grid)), rational(Fraction(index+1,grid))
            bounds.extend([f'(<= {low} {coordinate})', f'(<= {coordinate} {high})'])
        if record.get('conditional'):
            bounds.append(f"(<= cmax {rational(record['closest_upper'])})")
        need('(=> (= (+ (* d2 d2) 2) (* 4 d2)) (not (and ' + ' '.join(bounds) + ')))')
    need('(>= (* (- 4 d2) uz1) (+ (* 4 py1) (* d2 N1)))')
    for i in range(3,explicit):
        if projective:
            need(f'(>= (* py{i-1} N{i}) (* py{i} N{i-1}))')
        else:
            need(f'(>= py{i-1} py{i})')
    near_directions=[[] for _ in range(9)]
    for j in range(1,explicit):
        for i in range(j):
            nn=define(f'n{i}_{j}',product(norms[i],norms[j]))
            pp=define(f'p{i}_{j}',dot(feet[i],feet[j]))
            uu=define(f'u{i}_{j}',dot(dirs[i],dirs[j]))
            bb=define(f'r{i}_{j}',f'(+ {dot(mom[i],dirs[j])} {dot(mom[j],dirs[i])})')
            if cap_cuts:
                # Directions within arctan(10^-16) of one actual axis share its cap.
                scale=10**32
                name=f'closeDir{i}_{j}'
                out.append(f'(define-fun {name} () Bool (>= (* {scale+1} {uu} {uu}) (* {scale} {nn} {nn})))')
                near_directions[i].append(name)
                near_directions[j].append(name)
            need(f'(<= {pp} (* {closest} {nn}))')
            # Sharp clearance envelope projected to the two dot products.
            gap=define(f'ch{i}_{j}',f'(- {nn} {pp})')
            need(f'(>= (* {gap} {gap}) (* d2 (- (* {nn} {nn}) (* {uu} {uu}))))')
            for bearing in [uu,f'(- {uu})']:
                high=f'(>= (* (+ 4 d2) {bearing}) (* (- 4 d2) {nn}))'
                bound=f'(<= (+ (* 4 {pp}) (* d2 {nn})) (* (- 4 d2) {bearing}))'
                need(f'(=> {high} {bound})')
            need(f'(>= (* 2 (- {nn} {pp})) (* {target} {nn}))')
            need(f'(>= (* {bb} {bb}) (* {target} (- (* {nn} {nn}) (* {uu} {uu}))))')
    if cap_cuts:
        for incident in near_directions:
            for left,right in combinations(incident,2):
                need(f'(not (and {left} {right}))')
    if eliminate_bearing:
        from final_bearing_smt import add_last_line
        add_last_line(out,feet,dirs,mom,norms)
    # Any three axes at squared clearance 366/625 have two foot dots below 51/200.
    # The guard lets the lower-clearance regression control use this same generator.
    foot_dots = {}
    denominators = {}
    foot_norms = [*norms, 'footN'] if eliminate_bearing else norms
    long_edges = {}
    near_edges = {}
    opposite_edges = {}
    for i, j in combinations(range(9), 2):
        if eliminate_bearing and j == 8:
            numerator, denominator = f'lastDot{i}', f'lastH{i}'
        else:
            numerator, denominator = f'p{i}_{j}', f'n{i}_{j}'
        key = (i, j)
        foot_dots[key], denominators[key] = numerator, denominator
        long_edges[key] = f'longFoot{i}_{j}'
        near_edges[key] = f'nearFoot{i}_{j}'
        opposite_edges[key] = f'farFoot{i}_{j}'
        out.append(f'(define-fun {long_edges[key]} () Bool (< (* 200 {numerator}) (* 51 {denominator})))')
        out.append(f'(define-fun {near_edges[key]} () Bool (>= (* 2 {numerator}) {denominator}))')
        out.append(f'(define-fun {opposite_edges[key]} () Bool (< (* 20 {numerator}) (* 3 {denominator})))')
    # The two closest feet are axes 0 and 1. The rotation certificate forces
    # another unordered pair above the cutoff at clearance at least 7653/10000.
    second_pair = [
        f'(> (* 3 {value}) {denominators[pair]})'
        for pair, value in foot_dots.items() if pair != (0, 1)
    ]
    rotation_guard = rational(Fraction(7653, 10000)**2)
    need(f'(=> (>= d2 {rotation_guard}) (> (* 4000 cmax) 2197))')
    need(f'(=> (>= d2 {rotation_guard}) (or ' + ' '.join(second_pair) + '))')
    # At octagonal clearance the excluded Tammes octet gives a strict cut
    # at s=(3-2*d2)/7. At other clearances the ordinary Tammes bound gives
    # the rational fallback s > 653/2500, including the regression witness.
    cut = define('eightCut7', '(ite (= (+ (* d2 d2) 2) (* 4 d2)) '
                              '(- 3 (* 2 d2)) (/ 4571 2500))')
    # Deleting any non-anchor already leaves the closest pair.
    for omitted in (0, 1):
        eight_foot_pairs = [
            f'(> (* 7 {value}) (* {cut} {denominators[pair]}))'
            for pair, value in foot_dots.items() if omitted not in pair
        ]
        need('(or ' + ' '.join(eight_foot_pairs) + ')')
    clearance_guard = '(>= (* 625 d2) 366)'
    for i, j, k in combinations(range(9), 3):
        add_cap_constraints((i, j, k), foot_norms, foot_dots, denominators, clearance_guard, define, need)
        edges = [(i,j), (i,k), (j,k)]
        need(f'(=> {clearance_guard} (or ' + ' '.join(long_edges[e] for e in edges) + '))')
        for opposite in edges:
            a, b = [near_edges[e] for e in edges if e != opposite]
            need(f'(=> (and {clearance_guard} {a} {b}) {opposite_edges[opposite]})')
    for i in range(9):
        incident = [f'(ite {flag} 1.0 0.0)' for e, flag in near_edges.items() if i in e]
        need(f'(=> {clearance_guard} (<= (+ ' + ' '.join(incident) + ') 2.0))')
    out.append('(check-sat)')
    return '\n'.join(out)+'\n'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int,nargs='?')
    p.add_argument('--all-poses',action='store_true',help='cover every closest pose with one system')
    p.add_argument('--depth',type=int,default=3)
    p.add_argument('--solve',action='store_true');p.add_argument('--timeout-ms',type=int,default=0)
    p.add_argument('--cap-cuts',action='store_true',help='add the near-parallel matching constraints')
    p.add_argument('--projective',action='store_true',help='use three bounded coordinates for each outsider')
    p.add_argument('--eliminate-bearing',action='store_true',help='test the last direction by finite quadratic-root decisions')
    args=p.parse_args()
    if args.depth<0 or args.timeout_ms<0:p.error('Negative depth or timeout')
    if args.all_poses == (args.index is not None):
        p.error('Choose either a cube index or --all-poses')
    boxes=cells(args.depth) if not args.all_poses else []
    if not args.all_poses and not 0<=args.index<len(boxes):p.error(f'Index must be in 0..{len(boxes)-1}')
    cube = None if args.all_poses else boxes[args.index]
    smt=instance(cube,args.depth,args.timeout_ms,args.cap_cuts,args.projective,args.eliminate_bearing)
    if args.solve:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'three-doublets'))
        from z3replay import solve
        print(solve(smt))
    else:print(smt,end='')


if __name__=='__main__':
    main()
