"""A short pair of feet has close direction axes and consistent transverse signs."""
from itertools import combinations
from star import frame


def constraints(shape, word):
    types = shape.split('-')[0]
    if len(types) != 6 or types.count('3') != 3:
        raise ValueError('A short pair is forced only for a full nine-axis frame')
    _, orders = frame(shape,word)
    groups = []
    count = 0
    for typ in types:
        size = 1 if typ == '3' else 2
        groups.append(list(range(count,count+size)))
        count += size
    tests = []
    for pair in groups:
        if len(pair)==2:
            a,b=[f'a{k}'for k in pair]
            diff=f'(- {a} {b})'
            tests.append(f'(or (and (> {diff} (- 60)) (< {diff} 60)) (< {diff} (- 300)) (> {diff} 300))')

    def positive(i,j,p):
        ray, outgoing=orders[i][j]
        global_sign=outgoing*(1 if i<j else -1)
        angle=f'z{i}_{ray+(len(types)-1)*(global_sign<0)}'
        foot=f'a{p}'
        return f'(or (and (> {foot} {angle}) (< {foot} (+ {angle} 180))) (< {foot} (- {angle} 180)))'
    for e,(i,j) in enumerate(combinations(range(6),2)):
        side=f'side{i}{j}'
        for p in groups[i]:
            for q in groups[j]:
                hp,hq=f'h{p}_{e}',f'h{q}_{e}'
                diff=f'(- {hp} {hq})'
                same=f'(= {positive(i,j,p)} {positive(j,i,q)})'
                tests.append(f'(and (> {diff} (- 60)) (< {diff} 60) (or (and (< {side} 41) {same}) (and (> {side} 139) (not {same}))))')
    return '(assert (or '+' '.join(tests)+'))'
