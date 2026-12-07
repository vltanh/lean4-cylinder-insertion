"""Verify the fourteen possible sign patterns for a fourth direction."""
import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent

def representative(code):
    pairs = [(code >> (2*i)) & 3 for i in range(3)]
    # Invert every foot and exchange the positive and negative cycle endpoints.
    inverted = [((p ^ 3) >> 1) | (((p ^ 3) & 1) << 1) for p in pairs]
    return min(sum(v[(i+r)%3] << (2*i) for i in range(3))
               for v in (pairs, inverted) for r in range(3))

def cyclic_shape(shape):
    from itertools import combinations
    types, raw = shape.split('-')
    if len(types)!=6 or types.count('3')!=3:
        return False
    pairs = [i for i,t in enumerate(types) if t!='3']
    roles = {e:int(k)//2 for e,k in zip(combinations(range(6),2),raw)}
    def outer(i,j):
        a,b=sorted((i,j))
        return {0:None, 1:a, 2:b}[roles[a,b]]
    for first,second,third in (pairs, [pairs[0],pairs[2],pairs[1]]):
        if all(outer(i,j)==i for i,j in ((first,second),(second,third),(third,first))):
            return True
    return False

def check(workers):
    classes = sorted({representative(i) for i in range(64)})
    if len(classes)!=14:
        raise ValueError('Unexpected sign census')
    with TemporaryDirectory() as work:
        binary = Path(work)/'cycle'
        subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                        str(HERE/'check.cpp'),'-o',str(binary)],check=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures=[pool.submit(subprocess.run,[binary,str(i)],check=True) for i in classes]
            for job in futures:
                job.result()
    print('Every seventh-line sign pattern is excluded.',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=1)
    check(parser.parse_args().workers)
