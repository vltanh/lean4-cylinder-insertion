"""Eliminate the last line direction by checking the boundaries of eight quadratic inequalities."""


def add_last_line(out, feet, directions, moments, norms):
    from anchor_instances import dot

    def define(name, expr):
        out.append(f'(define-fun {name} () Real {expr})')
        return name

    def need(expr):
        out.append(f'(assert {expr})')

    for name in ('footA','footB'):
        out.append(f'(declare-const {name} Real)')
    aa=define('footAA','(* footA footA)')
    bb=define('footBB','(* footB footB)')
    ab=define('footAB','(* 2 footA footB)')
    norm=define('footN',f'(+ 1 {aa} {bb})')
    foot=['(* 2 footA)',f'(- (+ {aa} {bb}) 1)','(* 2 footB)']
    first=[f'(+ (- 1 {aa}) {bb})','(* 2 footA)',f'(- {ab})']
    second=[f'(- {ab})','(* 2 footB)',f'(+ (- 1 {bb}) {aa})']
    need(f'(<= (* d2 {norm}) 4)')
    need(f'(>= (* {feet[-1][1]} {norm}) (* {foot[1]} {norms[-1]}))')
    forms=[]
    for i,(p,u,m,n) in enumerate(zip(feet,directions,moments,norms)):
        denominator=define(f'lastH{i}',f'(* {norm} {n})')
        correlation=define(f'lastDot{i}',dot(foot,p))
        need(f'(<= {correlation} (* cmax {denominator}))')
        need(f'(>= (* 2 (- {denominator} {correlation})) (* d2 {denominator}))')
        b0=define(f'lastU{i}a',dot(u,first))
        b1=define(f'lastU{i}b',dot(u,second))
        l0=define(f'lastR{i}a',f'(+ {b1} {dot(m,first)})')
        l1=define(f'lastR{i}b',f'(- {dot(m,second)} {b0})')
        diagonal=define(f'lastD{i}',f'(* d2 {denominator} {denominator})')
        def diag(l,b):return f'(- (+ (* {l} {l}) (* d2 {b} {b})) {diagonal})'
        a=define(f'qa{i}',diag(l0,b0))
        b=define(f'qb{i}',f'(* 2 (+ (* {l0} {l1}) (* d2 {b0} {b1})))')
        c=define(f'qc{i}',diag(l1,b1))
        forms.append((a,b,c))
    # On K>=0 this is exactly U+V sqrt(K)>=0, including either equality.
    out.append('''(define-fun rootSign ((U Real) (V Real) (K Real)) Bool
      (or (and (>= U 0) (or (>= V 0) (>= (* U U) (* V V K))))
          (and (>= V 0) (>= (* V V K) (* U U)))))''')
    candidates=['(and '+' '.join(f'(>= {c} 0)' for _,_,c in forms)+')']
    for i,(a,b,c) in enumerate(forms):
        disc=define(f'disc{i}',f'(- (* {b} {b}) (* 4 {a} {c}))')
        linear=[f'(= {c} 0)',f'(not (= {b} 0))']
        roots=[[f'(not (= {c} 0))',f'(>= {disc} 0)'] for _ in range(2)]
        for j,(aj,bj,cj) in enumerate(forms):
            if i==j:continue
            linear.append(f'(>= (+ (* {b} {b} {aj}) (* (- {a}) {b} {bj}) (* {a} {a} {cj})) 0)')
            u=define(f'base{i}_{j}',
                f'(+ (* 4 {c} {c} {aj}) (* (- 2) {c} {b} {bj}) (* {cj} (+ (* {b} {b}) {disc})))')
            v=define(f'rad{i}_{j}',f'(* 2 (- (* {c} {bj}) (* {b} {cj})))')
            roots[0].append(f'(rootSign {u} {v} {disc})')
            roots[1].append(f'(rootSign {u} (- {v}) {disc})')
        candidates.extend('(and '+' '.join(conditions)+')' for conditions in [linear,*roots])
    need('(or '+' '.join(candidates)+')')
