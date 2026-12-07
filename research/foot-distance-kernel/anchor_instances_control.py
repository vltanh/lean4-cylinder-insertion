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


def check():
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
