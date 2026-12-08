"""Rebuild the finite nine-direction sign system for all-skew label 46."""
from pathlib import Path
from itertools import combinations
import argparse
import csv
import multiprocessing
import subprocess
import sys
import tempfile
import json

HERE=Path(__file__).resolve().parent
GEO=HERE.parent
ANGULAR=GEO/'two_pairs'/'angular7'
DOUBLET=GEO/'doublet_splitters'
sys.path.insert(0,str(GEO/'two_pairs'))
from lp_model import rows
sys.path.insert(0,str(GEO/'three_pairs'))
from z3replay import solve
sys.path.insert(0,str(ANGULAR))
from angles import formula

def angle_test(item):
    s,w=item
    result=solve(formula(s,w))
    if result!='unsat':
        raise AssertionError((s,w,result))
    return 1

def tables(lines,mask):
    result=[]
    for line in lines.splitlines():
        parts=line.split()
        if parts[0]=='T':
            sign,*perm=map(int,parts[1:])
            assert sorted(perm)==list(range(20))
            result[-1][4].append((sign,perm))
        else:
            keep=int(parts[0]);picks=tuple(map(int,parts[3:]))
            assert len(picks)==20 and len(set(picks))==20
            result.append((keep,parts[1],parts[2],picks,[]))
    assert len(result)==84 and len({t[0] for t in result})==84
    triples=sorted(combinations(range(6),3),key=lambda t:sum(1<<j for j in t))
    global_triples=sorted(combinations(range(9),3),key=lambda t:sum(1<<j for j in t))
    edges=list(combinations(range(6),2))
    def sign_code(name):
        typ,code=name.split('-')
        assert typ=='333333'
        return dict(zip(edges,map(int,code),strict=True))
    for keep,raw,name,J,transforms in result:
        local=[j for j in range(9)if keep>>j&1];assert len(local)==6
        assert J==tuple(global_triples.index(tuple(local[i]for i in t))for t in triples)
        edge=sign_code(raw);target=sign_code(name)
        assert all(edge[i,j]==((mask>>(local[j]*(local[j]-1)//2+local[i]))&1)for i,j in edges)
        for sign,perm in transforms:
            # Recover the underlying relabeling from the action on triples.
            lift=[]
            for i in range(6):
                common=set.intersection(*(set(triples[perm[t]])for t,tri in enumerate(triples)if i in tri))
                assert len(common)==1
                lift.append(common.pop())
            assert sorted(lift)==list(range(6))
            parity=0
            for t,tri in enumerate(triples):
                a,b,c=(lift[i]for i in tri)
                assert triples[perm[t]]==tuple(sorted((a,b,c)))
                parity|=((a>b)^(a>c)^(b>c))<<t
            possible=False
            for switch in range(64):
                value=parity
                for t,(i,j,k) in enumerate(triples):
                    value^=(((switch>>i)^(switch>>j)^(switch>>k))&1)<<t
                if value!=sign:continue
                global_signs={target[i,j]^edge[tuple(sorted((lift[i],lift[j])))]^(((switch>>i)^(switch>>j))&1)for i,j in edges}
                if len(global_signs)==1:possible=True;break
            assert possible
    return result

def six_clauses(known,records):
    clauses=set();used=set()
    for st,word in known:
        for keep,raw,shape,J,transforms in records:
            if shape!=st:continue
            for sign,p in transforms:
                for canonical in (word,word^((1<<20)-1)):
                    raw=sum((((canonical^sign)>>j)&1)<<k for j,k in enumerate(p))
                    forward=sign^sum(((raw>>k)&1)<<j for j,k in enumerate(p))
                    assert forward==canonical
                    used.add((st,word))
                    clauses.add('(assert (or '+' '.join(f'(not t{k})'if raw>>j&1 else f't{k}'for j,k in enumerate(J))+'))')
    assert used==set(known)
    return sorted(clauses)

def lex_leaders(lines,mask):
    triples=sorted(combinations(range(9),3),key=lambda x:sum(1<<j for j in x))
    def edge(i,j):
        i,j=sorted((i,j));return (mask>>(j*(j-1)//2+i))&1
    common=[];seen=set();mirrors=[0,0]
    for l in lines.splitlines():
        number,mirror,*v=map(int,l.split());p=v[:9];rev=v[9:18];action=v[18:]
        assert sorted(p)==list(range(9)) and set(rev)<={0,1} and mirror in (0,1)
        assert len(action)==84 and (tuple(p),mirror,tuple(rev))not in seen
        seen.add((tuple(p),mirror,tuple(rev)));mirrors[mirror]+=1
        for i,j in combinations(range(9),2):
            assert edge(i,j)==(edge(p[i],p[j])^mirror^rev[i]^rev[j])
        for t,(i,j,k) in enumerate(triples):
            a,b,c=p[i],p[j],p[k]
            sign=rev[i]^rev[j]^rev[k]^(a>b)^(a>c)^(b>c)
            assert action[t]==2*triples.index(tuple(sorted((a,b,c))))+sign
        if not number:continue
        def image(v):return f'(not t{v//2})'if v%2 else f't{v//2}'
        f=image(action[0]);expr='true'
        for i in range(14,0,-1):
            y=f'(xor {image(action[i])} {f})';x=f't{i}'
            expr=f'(or (and (not {x}) {y})(and (= {x} {y}) {expr}))'
        common.append('(assert '+expr+')')
    assert len(seen)==144 and all(mirrors)
    return common,mirrors

def check_farkas(tmp):
    here=DOUBLET/'projections'
    models=json.loads((here/'lp-models.json').read_text())
    certs=json.loads((here/'farkas.json').read_text())
    for k,(full,weights)in certs.items():
        a,b,n=rows(models[int(k)],bool(full));v=[0]*n;tot=0
        for j,c in weights:
            assert type(c)is int and c>0 and 0<=j<len(a)
            tot+=c*b[j]
            for f,y in a[j].items():v[f]+=c*y
        assert not any(v) and tot<0
    ids=tmp/'verified.txt';ids.write_text(''.join(k+'\n'for k in certs))
    return here/'lp-models.json',ids

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--smt',type=Path,help='also export the final generated SMT-LIB file')
    parser.add_argument('--without-symmetry', action='store_true',
                        help='omit all symmetry-breaking inequalities from the final decision')
    args=parser.parse_args()
    masks=GEO.parent/'chirality'/'mirror-classes.txt'
    mask=int(masks.read_text().split()[46])
    inputs=DOUBLET/'angular46'/'angular.csv'
    from_csv=lambda p:[(s,int(w))for s,w in csv.reader(p.open())]
    local=from_csv(inputs);six=from_csv(HERE/'six_angles.csv')
    # Only all-singleton subpatterns of the older catalogue can be used here.
    small=[(s,w) for s,w in local if set(s.split('-')[0])=={'3'}]
    assert len(six)==55 and all(s.startswith('333333-')for s,w in six)
    with multiprocessing.Pool(args.workers)as pool:
        number=sum(pool.imap_unordered(angle_test,small+six,chunksize=1))
    print('Verified angular systems:',number,'of which',len(six),'use six directions',flush=True)
    with tempfile.TemporaryDirectory()as directory:
        tmp=Path(directory)
        def build(name):
            exe=tmp/name
            subprocess.run(['g++','-O3','-std=c++17',HERE/(name+'.cpp'),'-o',exe],check=True)
            return exe
        models,ids=check_farkas(tmp)
        base=subprocess.check_output([build('kernel'),masks,models,ids,inputs],text=True)
        restrictions=tables(subprocess.check_output([build('sixmaps'),masks],text=True),mask)
        cuts=six_clauses(six,restrictions)
        symmetry,mirrors=lex_leaders(subprocess.check_output([build('symmetries'),masks],text=True),mask)
        core=base.replace('(check-sat)','').replace('(set-option :timeout 12000)','')
        if args.without_symmetry:
            symmetry = []
        src=core+'\n'+'\n'.join(cuts+symmetry)+'\n(check-sat-using (then simplify sat))'
        if args.smt:args.smt.write_text(src)
        print('Six-direction clauses:',len(cuts),'verified symmetries:',mirrors,flush=True)
        result=solve(src);print('Final Boolean decision:',result,flush=True);assert result=='unsat'
if __name__=='__main__':main()
