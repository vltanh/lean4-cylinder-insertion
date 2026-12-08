"""Polynomial cap constraints on three normalized tangency feet."""


def add_cap_constraints(indices, norms, dots, denominators, guard, define, need):
    i, j, k = indices
    common = define(f'capNorm{i}_{j}_{k}', f'(* {denominators[i,j]} {norms[k]})')
    # The three coordinates are the actual dot products multiplied by common.
    scaled = [define(f'capDot{a}_{b}_{other}', f'(* {dots[a,b]} {norms[other]})')
              for a, b, other in [(i,j,k), (j,k,i), (i,k,j)]]
    x, y, z = scaled
    squares = define(f'capSquares{i}_{j}_{k}', f'(+ (* {x} {x}) (* {y} {y}) (* {z} {z}))')
    gram = define(f'capGram{i}_{j}_{k}',
                  f'(- (+ (* {common} {common} {common}) (* 2 {x} {y} {z})) (* {common} {squares}))')
    area = define(f'capArea{i}_{j}_{k}',
                  f'(- (+ (* 3 {common} {common}) (* 2 (+ (* {x} {y}) (* {x} {z}) (* {y} {z})))) '
                  f'(* 2 {common} (+ {x} {y} {z})) {squares})')
    need(f'(=> {guard} (< (* 625 {gram}) (* 361 {common} {area})))')
    for edge, side, other in [(x,y,z), (y,x,z), (z,x,y)]:
        # Midpoint dot with the third foot equals (side+other)/sqrt(2+2*edge)
        # before the homogeneous rescaling. Preserve the negative-root branch.
        total = f'(+ {side} {other})'
        need(f'(=> (and {guard} (>= (* 625 {edge}) (* 97 {common}))) '
             f'(or (< {total} 0) (< (* 625 {total} {total}) (* 722 {common} (+ {common} {edge})))))')
