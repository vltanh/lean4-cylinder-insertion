"""Evaluate the generated closest-pair system on an exact nine-line control."""
from fractions import Fraction as F
import json
from pathlib import Path
import re
import sys

from anchor_control import ROOT,closeframes,frame,reverse
from anchor_instances import instance,rational

sys.path.insert(0,str(ROOT/"three-doublets"))
from z3replay import solve


def ground(source,values):
    def constant(match):
        name=match.group(1)
        return f'(define-fun {name} () Real {rational(values[name])})'
    return re.sub(r'\(declare-const (\w+) Real\)',constant,source)


def check_caps():
    from foot_caps import add_cap_constraints

    # Pair (0,1) just fits the cap across a diameter. The poles on its two
    # sides test the strict threshold and the negative square-root branch.
    for third_dot, verdict in [(F(19,25), 'unsat'), (F(-19,25), 'sat')]:
        forms = ['(set-logic QF_NRA)']
        def define(name, value):
            forms.append(f'(define-fun {name} () Real {value})')
            return name
        def need(expr):
            forms.append(f'(assert {expr})')
        norms = [2, 3, 5]
        data = {(0,1):F(97,625), (0,2):third_dot, (1,2):third_dot}
        den = {pair:norms[pair[0]]*norms[pair[1]] for pair in data}
        dots = {pair:rational(value*den[pair]) for pair,value in data.items()}
        add_cap_constraints((0,1,2), norms, dots, den, 'true', define, need)
        if solve('\n'.join(forms + ['(check-sat)'])) != verdict:
            raise ValueError('Spherical cap control failed')


def check():
    check_caps()
    data=json.loads((ROOT/'packing-witness/nine-refined.json').read_text())
    q=closeframes(data['quaternions'])
    w,b,c,e=q[1]
    assert b!=0
    h=F(*data['clearance'])
    values=dict(d2=h*h,cmax=frame(q[1])[0][1],b=F(b,w),t=F(c,b),e=F(e,w))
    for i,row in enumerate(q[2:-1],2):
        if abs(row[1])>abs(row[3]):row=reverse(row)
        for name,entry in zip("wxy",row[:3]):
            values[f'{name}{i}']=F(entry,row[3])
    last=frame(q[-1])[0]
    values.update(footA=last[0]/(1-last[1]),footB=last[2]/(1-last[1]))
    source=instance(None,3,0,True,True,True)
    target='(assert (and (< (/ 1 2) d2) (< d2 1) (= (+ (* d2 d2) 2) (* 4 d2))))'
    assert source.count(target)==1
    source=source.replace(target,'')
    result=solve(ground(source,values))
    if result!='sat':raise ValueError(result)
    print('All generated assertions hold at the rational control clearance, including the final bearing.')

if __name__=='__main__':check()
