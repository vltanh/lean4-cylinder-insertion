"""Replay named exclusions among the 13 coarse closest-foot boxes."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from itertools import product
from anchor_cells import cells,possible


def survives(box,cutoff,limit,start_depth=3):
    """Return whether any descendant could have foot dot strictly above cutoff."""
    stack=[(box,start_depth)];visited=0
    while stack:
        (b,c,e),depth=stack.pop()
        visited+=1;n=2**depth
        if not possible((b,c,e),n):continue
        r=b*b+e*e
        s=n*n+(c+1)**2
        if (s-r)*cutoff.denominator<=cutoff.numerator*(s+r):continue
        if depth==limit:return True,visited
        for i,j,k in product([0,1],repeat=3):
            stack.append(((2*b+i,2*c+j,2*e+k),depth+1))
    return False,visited


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--depth',type=int,default=12)
    p.add_argument('--verify',action='store_true',help='replay all Fourier certificates before reporting the ledger')
    p.add_argument('--native',type=Path,help='optional compiled Bernstein verifier for --verify')
    args=p.parse_args()
    if args.depth<3:p.error('Depth must be at least three')
    cutoff=F(109,200)
    directory=Path(__file__).resolve().parent
    if args.verify and not args.native:
        with TemporaryDirectory() as tmp:
            native=Path(tmp)/'bernstein.so'
            subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-fsanitize=undefined',
                            '-fno-sanitize-recover=all',str(directory/'bernstein_cover.cpp'),
                            '-o',str(native)],check=True)
            subprocess.run([sys.executable,__file__,'--verify','--depth',str(args.depth),
                            '--native',str(native)],check=True)
        return
    def verify(path,threshold):
        if args.verify:
            command=[sys.executable,str(directory/'check_foot_kernel.py'),str(path),str(threshold)]
            if args.native:command.extend(['--native',str(args.native.resolve()),'--combine','--symmetry'])
            subprocess.run(command,check=True)
    verify(directory/'close-545.json', cutoff)
    boxes=cells(3)
    excluded=[]
    for i,b in enumerate(boxes):
        ok,n=survives(b,cutoff,args.depth)
        if not ok:
            excluded.append(i);print('Excluded',i,b,'after',n,'boxes')
    for path in sorted(directory.glob('cube-*.json')):
        certificate=json.loads(path.read_text())
        box=tuple(certificate['cube'])
        index=boxes.index(box)
        assert path.name==f'cube-{index:02}.json' and 'anchor_bound' in certificate
        verify(path,certificate['cutoff'])
        print('Distinguished-pair exclusion',index,box,path.name)
        if index not in excluded:excluded.append(index)
    moments=directory/'anchored-moment'
    for path in sorted(moments.glob('cube-*.json')):
        record=json.loads(path.read_text())
        if record.get('conditional', False):
            raise ValueError('A conditional certificate cannot close a whole original cube')
        box=tuple(record['cube'])
        index=boxes.index(box)
        if path.name!=f'cube-{index:02}.json':
            raise ValueError('Moment certificate names a different cube')
        if args.verify:
            subprocess.run([sys.executable,str(moments/'replay.py'),str(path),
                            '--native',str(args.native.resolve())],check=True)
        print('Seven-outsider moment exclusion',index,box,path.name)
        if index not in excluded:excluded.append(index)
    for path in sorted(moments.glob('portion-*.json')):
        record=json.loads(path.read_text())
        cube=tuple(record['cube'])
        if not record.get('conditional') or path.name!=f'portion-{boxes.index(cube):02}.json':
            raise ValueError('Expected a conditional certificate for the named cube')
        if args.verify:
            subprocess.run([sys.executable,str(moments/'replay.py'),str(path),
                            '--native',str(args.native.resolve())],check=True)
        depth=5
        factor=2**(depth-3)
        local=[cell for cell in cells(depth) if tuple(x//factor for x in cell)==cube]
        viable=[cell for cell in local if survives(cell,cutoff,max(args.depth,depth),depth)[0]]
        threshold=F(record['closest_upper'])
        closed=[cell for cell in viable
                if not survives(cell,threshold,max(args.depth,depth),depth)[0]]
        print(f'Cube {boxes.index(cube)} requires closest-foot dot > {threshold}.')
        print(f'At width 1/{2**depth}, closed {len(closed)} of {len(viable)} previously retained cells:',closed)
    if not args.verify:
        print('Fourier exclusions use the archived certificates. Use --verify for a complete replay.')
    print('Remaining original indices:',[i for i in range(len(boxes)) if i not in excluded])


if __name__=='__main__':
    main()
