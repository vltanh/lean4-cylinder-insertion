"""Checked projection restrictions and exhaustive labeled seven-direction frame generation."""
from concurrent.futures import ProcessPoolExecutor
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def _angular(job):
    root, shape, method = job
    previous = root / 'research/three-doublet-hemispheres'
    sys.path.insert(0, str(previous))
    spec = importlib.util.spec_from_file_location('three_pair_replay', previous / 'replay.py')
    earlier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(earlier)
    # Every reoriented positive four-direction circuit has word 5 up to
    # reversing all triple signs.
    earlier.angle_check((None, shape, 5, method), root / 'research/three-doublets')
    return 1


def surviving_orders(repository, targets, workdir, workers=1):
    root = Path(repository).resolve()
    tmp = Path(workdir).resolve() / 'projection'
    tmp.mkdir(parents=True, exist_ok=True)
    targets = set(targets)
    if not targets or not all(type(b) is int and 0 <= b < 1024 for b in targets):
        raise ValueError('Unknown primary sign label')
    two = root / 'classification/geometry/two_pairs'
    three = root / 'classification/geometry/three_pairs'
    source = root / 'research/three-doublets'
    upstream = root / 'research/three-doublet-hemispheres'

    def build(name, source, *options):
        binary = tmp / name
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined',
                        '-fno-sanitize-recover=undefined',*options,str(source),
                        '-o',str(binary)], check=True)
        return binary

    # These outward bounds enter both the original grouping filter and each
    # rational four-direction angular system.
    cap = subprocess.check_output([sys.executable,source/'cap_table.py']).strip()
    if any(cap != (directory/'cap_cos.h').read_bytes().strip()
           for directory in (two,three,source)):
        raise ValueError('Cosine table mismatch')
    (tmp/'fine_table.py').write_bytes((source/'fine_table.py').read_bytes())
    subprocess.run([sys.executable,tmp/'fine_table.py'],check=True,stdout=subprocess.DEVNULL)
    if json.loads((tmp/'fine_weights.json').read_text()) != json.loads((source/'fine_weights.json').read_text()):
        raise ValueError('Certified cosine bounds mismatch')
    archive = json.loads((HERE / 'projection_certificates.json').read_text())
    def valid_name(name):
        types, codes = name.split('-')
        n = len(types)
        return n in (4,5) and set(types)<=set('0123') and len(codes)==n*(n-1)//2 and set(codes)<=set('012345')
    if not all(valid_name(shape) for rows in archive.values() for shape in rows):
        raise ValueError('Malformed projection model')
    sys.path.insert(0, str(three))
    from lp_model import rows
    bad = set()
    for shape, (full, terms) in archive['farkas'].items():
        lhs, rhs, size = rows(shape, bool(full))
        total = [0]*size
        bound = 0
        for i, w in terms:
            if type(i) is not int or type(w) is not int or w<=0 or not 0<=i<len(rhs):
                raise ValueError(f'Invalid Farkas term in {shape}')
            for j, v in lhs[i].items():
                total[j] += w*v
            bound += w*rhs[i]
        if bound>=0 or any(total):
            raise ValueError(f'Invalid Farkas certificate for {shape}')
        bad.add(shape)
    angles=archive['angle']
    if set(angles)&bad or any(len(s.split('-')[0])!=4 for s in angles):
        raise ValueError('Invalid angular kernel directory')
    jobs=[(root,s,m) for s,m in angles.items()]
    if workers==1:
        for job in jobs:_angular(job)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:list(pool.map(_angular,jobs))
    bad.update(angles)
    weakened=archive['weakened']
    if set(weakened)&bad or not set(weakened.values())<=bad:
        raise ValueError('Unproved weakening dependency')
    pairs=''.join(f'{shape} {seed}\n' for shape,seed in weakened.items())
    subprocess.run([build('weakening', HERE/'weakening.cpp','-I',str(two))],input=pairs.encode(),check=True)
    bad.update(weakened)
    def path(name):return tmp / name
    # The order checker only needs a lookup table for forbidden kernels.
    # Every unlisted model is allowed.
    path('kernels.json').write_text(json.dumps(sorted(bad),separators=(',',':'))+'\n')
    path('forbidden.txt').write_text(''.join(f'{i}\n' for i in range(len(bad))))
    path('labels.txt').write_text(''.join(f'{b}\n' for b in sorted(targets)))
    enum=root/'checkpoint/enumerate_chiralities.cpp'
    stream=subprocess.check_output([build('labels',enum),'--up-to-reflection'])
    masks=stream.splitlines()
    if len(masks)!=1024 or len(set(masks))!=1024:
        raise ValueError('Invalid primary sign census')
    selected=b''.join(str(b).encode()+b' '+masks[b]+b'\n' for b in sorted(targets))
    groups=subprocess.check_output([build('groups',upstream/'groupings.cpp','-I',str(two))],input=selected)
    with path('forms.csv').open('wb') as f:
        subprocess.run([build('shapes',HERE/'shape_rows.cpp','-I',str(two))],input=groups,stdout=f,check=True)
    with path('forms.csv').open() as f:
        represented={int(row[0]) for row in csv.reader(f)}
    if represented!=targets:raise ValueError('Missing or unexpected groupings')
    subprocess.run([build('determinants',two/'generate7.cpp')],cwd=tmp,check=True)
    subprocess.run([build('orders',two/'angular7/orders.cpp'),path('forms.csv'),path('kernels.json'),
                    path('om7.dat'),path('forbidden.txt'),path('labels.txt'),path('orders.csv')],check=True)
    result={b:set() for b in targets}
    with path('orders.csv').open() as f:
        for label,shape,*words in csv.reader(f):
            result[int(label)].update((shape,int(w)) for w in words)
    return result
