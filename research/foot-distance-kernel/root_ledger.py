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
    p.add_argument('--refinement-depth',type=int,choices=range(5,9),default=5,
                   help='grid depth for reporting descendants of the original pose cells')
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
    stronger_cutoff = F(2197,4000)
    verify(directory/'close-54925.json', stronger_cutoff)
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
    moment_paths = sorted([*moments.glob('cube-*.json'), *moments.glob('portion-*.json'),
                           *moments.glob('subcell-*.json')])
    if args.verify and moment_paths:
        subprocess.run([sys.executable,str(moments/'replay.py'),*map(str,moment_paths),
                        '--native',str(args.native.resolve())],check=True)
    for path in sorted(moments.glob('cube-*.json')):
        record=json.loads(path.read_text())
        if record.get('conditional', False):
            raise ValueError('A conditional certificate cannot close a whole original cube')
        box=tuple(record['cube'])
        index=boxes.index(box)
        if path.name!=f'cube-{index:02}.json':
            raise ValueError('Moment certificate names a different cube')
        print('Seven-outsider moment exclusion',index,box,path.name)
        if index not in excluded:excluded.append(index)
    refined = {}
    fine_depth = 5
    fine_cells = cells(fine_depth)
    for path in sorted([*moments.glob('portion-*.json'), *moments.glob('subcell-*.json')]):
        record = json.loads(path.read_text())
        cell = tuple(record['cube'])
        if path.name.startswith('portion-'):
            if (not record.get('conditional') or record.get('depth',3) != 3 or
                    path.name != f'portion-{boxes.index(cell):02}.json'):
                raise ValueError('Expected a conditional certificate for the named cube')
            parent = cell
        else:
            if (record.get('depth') != fine_depth or record.get('conditional') or
                    cell not in fine_cells or
                    path.name != 'subcell-' + '-'.join(f'{x:02}' for x in cell) + '.json'):
                raise ValueError('Expected a complete subcell for the named lower corner')
            parent = tuple(x >> (fine_depth-3) for x in cell)
        item = refined.setdefault(parent, {'lower': cutoff, 'closed': set()})
        if record.get('conditional'):
            item['lower'] = max(item['lower'], F(record['closest_upper']))
        else:
            item['closed'].add(cell)
    retained_before = retained_after = 0
    report_depth = args.refinement_depth
    report_cells = fine_cells if report_depth == fine_depth else cells(report_depth)
    for index, parent in enumerate(boxes):
        if index in excluded:
            continue
        item = refined.get(parent, {'lower': cutoff, 'closed': set()})
        local = [cell for cell in report_cells
                 if tuple(x >> (report_depth-3) for x in cell) == parent]
        limit = max(args.depth, report_depth)
        viable = [cell for cell in local if survives(cell,cutoff,limit,report_depth)[0]]
        threshold = max(stronger_cutoff,item['lower'])
        previous = [cell for cell in viable
                    if tuple(x >> (report_depth-fine_depth) for x in cell) in item['closed'] or
                    not survives(cell,item['lower'],limit,report_depth)[0]]
        previous_set = set(previous)
        additional = [cell for cell in viable if cell not in previous_set and
                      not survives(cell,threshold,limit,report_depth)[0]]
        closed = previous + additional
        if additional:
            print(f'Cube {index}: the stronger global dot bound excludes {len(additional)} more cells at width 1/{2**report_depth}.')
        retained_before += len(viable)
        retained_after += len(viable)-len(closed)
        if parent in refined:
            print(f'Cube {index} requires closest-foot dot > {threshold}.')
            print(f'At width 1/{2**report_depth}, closed {len(closed)} of {len(viable)} previously retained cells.',
                  closed if report_depth == fine_depth else '')
        if len(closed)==len(viable) and index not in excluded:
            excluded.append(index)
    print(f'Fine-grid boxes retained across original open cubes: {retained_after} of {retained_before}.')
    if not args.verify:
        print('Fourier exclusions use the archived certificates. Use --verify for a complete replay.')
    print('Remaining original indices:',[i for i in range(len(boxes)) if i not in excluded])


if __name__=='__main__':
    main()
