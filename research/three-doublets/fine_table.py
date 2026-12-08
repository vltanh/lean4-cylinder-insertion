from fractions import Fraction as F
from math import ceil,factorial,gcd
from bisect import bisect_right
from pathlib import Path
import json
# Every facing angle is below 104 degrees; keep an endpoint strictly beyond 104.
H=100;M=10**8;piLo=F(314159,100000);n=104*H+2
cs=[]
for i in range(n):
 x=F(i,180*H)*piLo;v=F(1);u=F(1)
 for j in range(1,9):u=-u*x*x/((2*j-1)*2*j);v+=u
 cs.append(ceil(M*v))
assert cs[-1]+M<765*M//1000
cneg=[-i for i in cs];pairs=[]
for i,v in enumerate(cs):
 j=bisect_right(cneg,v-765*M//1000)-1
 if j>=0:pairs.append((i+1,j+1))
w1=[(1,0),(0,1),(1,1)]
for k,l in [(3,4),(2,3),(1,2),(1,3),(1,4),(1,6),(1,9),(1,15)]:w1+=[(k,l),(l,k)]
bounds=[(H*k,H*l,max(k*i+l*j for i,j in pairs))for k,l in w1]
Path(__file__).with_name('fine_weights.json').write_text(json.dumps(bounds));print(bounds)
