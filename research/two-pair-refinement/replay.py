"""Replay two-parallel-pair cells using angular restrictions and shared spherical half-sides."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HALF = HERE.parent / 'half-side-cells'
TWO = HERE.parent / 'two-doublet-coverage'
sys.path[:0] = [str(HERE), str(HALF), str(TWO), str(HERE.parent / 'straddled-outsiders')]
from projections import surviving_orders

spec = importlib.util.spec_from_file_location('half_side_checker', HALF/'replay.py')
half = importlib.util.module_from_spec(spec)
spec.loader.exec_module(half)
from upgrade_width import upgrade
from terminal_transport import METHODS as TRANSPORT_METHODS, check_terminal


def check_leaf(task):
    if task[0] != 'word' or task[1][2] == 'strict':
        half.check_leaf(task)
        return
    if task[1][2] == 'normalized-coordinate-cover':
        from normalized_pair import covers
        if not covers(*task[1][:2]):
            raise ValueError(f'Frame outside the normalized pair cover {task[1]}')
        return
    if task[1][2] in ('singleton-replacement', 'singleton-replacement-midpoint'):
        from singleton_replacement import check
        check(*task[1][:2], midpoint=task[1][2].endswith("-midpoint"))
        return
    if task[1][2] == 'six-straddled-outsiders':
        from exterior_limit import counts
        shape, word, _ = task[1]
        if type(word) is not int or not 0 <= word < 1 << 35 or max(counts(shape)) < 6:
            raise ValueError(f'The frame has fewer than six straddled outsiders: {task[1]}')
        return
    if task[1][2] == 'separated-pair-width':
        from separated_width import excluded
        shape, word, _ = task[1]
        if type(word) is not int or not 0 <= word < 1 << 35 or not excluded(shape):
            raise ValueError(f'Mutually exterior width bounds do not exclude {task[1]}')
        return
    if task[1][2] == 'exterior-coordinate-cover':
        from mutually_exterior import covers
        if not covers(*task[1][:2]):
            raise ValueError(f'Frame outside the exterior pair cover {task[1]}')
        return
    if task[1][2] == 'nested-coordinate-cover':
        from signed_pair import covers
        if not covers(*task[1][:2]):
            raise ValueError(f'Frame outside the nested-pair cover {task[1]}')
        return
    if task[1][2] in TRANSPORT_METHODS:
        check_terminal(*task[1])
        return
    from close533 import constraints as closest_pair
    from coarse_angular import formula as coarse
    from centering import constraints as centered_pairs
    from extrema import constraints as extrema
    from foot_metric import constraints as foot_metric
    from foot_triangles import constraints as foot_triangles
    from hemisphere import hemisphere
    from quant_center import constraints as centered_feet
    from side_order import comparisons
    from signed_turn import constraints as signed_turn
    from split_graph import constraints as reflected_graph
    from transport import constraints as transport, width_constraints as transport_widths
    from split_caps import split_constraints
    from strict_angles import strict
    from width_normalization import constraints as widths
    from z3replay import solve

    shape, word, method, *options = task[1]
    side_methods = {'closest', 'hemisphere-closest', 'centered', 'centered-closest', 'foot-triangles',
                    'ordered-centered-reflected'}
    graph_methods = {'centered-reflected', 'ordered-centered-reflected', 'reflected-turn'}
    turn_methods = {'signed-turn', 'reflected-turn', 'extremal-turn', 'polar-turn'}
    methods = side_methods | graph_methods | turn_methods
    types = shape.split('-')[0]
    if (method not in methods or len(types) != 7 or types.count('3') != 5
            or set(types) - set('0123') or not 0 <= word < 1 << 35):
        raise ValueError(f'Invalid seven-direction terminal record {task[1]}')
    if method == 'polar-turn':
        source = half.formula(shape, word, 'polar-volume')
        clauses = [transport(shape, word), transport_widths(shape),
                   signed_turn(shape, word, split_branches=True), comparisons(shape, word),
                   closest_pair(shape, word, global_54=True), centered_pairs(shape, role_dependent=True)]
    else:
        source = coarse(shape, word)
        clauses = [strict(shape, word), split_constraints(shape)]
        if method != 'extremal-turn':
            clauses.append(widths(shape, center_bounds=True))
        if method == 'hemisphere-closest':
            clauses.append(hemisphere(7, word))
        if method in side_methods:
            clauses.append(comparisons(shape, word))
        if method in ('closest', 'hemisphere-closest', 'centered-closest'):
            clauses.append(closest_pair(shape, word, global_54=True))
        if method == 'foot-triangles':
            clauses.extend((foot_metric(shape, word), foot_triangles(shape, word, Fraction(51,200), 5)))
        if method in {'centered', 'centered-closest'} | graph_methods:
            clauses.append(centered_feet(shape, word))
        if method in graph_methods:
            clauses.append(reflected_graph(shape, strength=4, step=5))
        if method in turn_methods:
            clauses.append(transport(shape, word))
            if method == 'extremal-turn':
                clauses.append(transport_widths(shape))
            clauses.append(signed_turn(shape, word, reflected=method == 'reflected-turn'))
            if method == 'extremal-turn':
                clauses.append(extrema(shape, word, sense=0, step=4))
    source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    if options:
        if (len(options) != 2 or any(type(v) is not int for v in options)
                or not 0 <= options[0] < 1 << 31 or options[1] not in (2, 6)):
            raise ValueError(f'Invalid solver options {options}')
        seed, arithmetic = options
        source = f'(set-option :smt.random_seed {seed})\n(set-option :smt.arith.solver {arithmetic})\n' + source
    if solve(source) != 'unsat':
        raise ValueError(f'Unresolved seven-direction frame {task[1]}')


def check(workers, archive_path=HERE/'certificates.json'):
    archive = json.loads(archive_path.read_text())
    targets = archive['targets']
    if (not targets or any(type(label) is not int or not 0 <= label < 1024 for label in targets)
            or targets != sorted(set(targets))):
        raise ValueError('Invalid primary sign labels')
    census = archive['projection_survivors']
    if (set(census) != {str(label) for label in targets}
            or any(type(count) is not int or count < 0 for count in census.values())):
        raise ValueError('Projection census disagrees with primary sign labels')
    expected = {label: census[str(label)] for label in targets}
    kernels = archive['kernels']
    terminals = archive['terminal']
    geometry = HERE.parent/'straddled-outsiders'
    methods = {row[2] for row in terminals}
    if 'normalized-coordinate-cover' in methods:
        from normalized_pair import check as check_normalized
        check_normalized(workers)
    if 'six-straddled-outsiders' in methods:
        subprocess.run([sys.executable, geometry/'check_six.py', '--workers', str(workers)], check=True)
    if 'separated-pair-width' in methods:
        subprocess.run([sys.executable, geometry/'check_width_bands.py', '--workers', str(workers)], check=True)
    if 'exterior-coordinate-cover' in methods:
        from mutually_exterior import check as check_exterior
        check_exterior(workers)
    if 'nested-coordinate-cover' in methods:
        from signed_pair import check as check_nested
        check_nested(workers)
    if any('turn' in method for method in methods) or methods & TRANSPORT_METHODS:
        subprocess.run([sys.executable, geometry/'check_capacity.py'], check=True)
    if methods & {'ordered-span-turn', 'transport-last-doublet'}:
        subprocess.run([sys.executable, geometry/'check_span.py'], check=True)
    if 'transport-last-doublet' in methods:
        subprocess.run([sys.executable, geometry/'check_blocks.py'], check=True)
    if methods & {'transport-last-doublet', 'nested-exterior-174'}:
        subprocess.run([sys.executable, geometry/'check_outside_graph.py',
                        '--workers', str(workers)], check=True)
    exterior = archive.get('wide_exterior', {})
    if not set(exterior) <= set(census):
        raise ValueError('Exterior certificate names an absent label')
    exterior_words = {(int(label), shape, word) for label, shapes in exterior.items()
                      for shape, words in shapes.items() for word in words}
    if exterior_words:
        from exterior_limit import impossible_upgraded
    if exterior_words or archive.get('exterior_strengthen') or methods & {'nested-exterior-174', 'exterior-transport', 'joint-star-transport', 'joint-foot-sectors'}:
        subprocess.run([sys.executable, geometry/'check_exterior_capacity.py',
                        '--workers', str(workers)], check=True)
    exterior_strengthen = archive.get('exterior_strengthen', {})
    if not set(exterior_strengthen) <= set(census):
        raise ValueError('Exterior width inference names an absent label')
    inferred = {(int(label), shape, word) for label, shapes in exterior_strengthen.items()
                for shape, words in shapes.items() for word in words}
    from exterior_limit import upgrade_exterior
    inferred_seen = set()
    exterior_seen = set()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        source_records = [half.source_record(reference) for reference in kernels]
        interval_methods = {record[2] for folder, field, record in source_records
                            if folder == 'foot-triangle-cells' and field == 'kernels'}
        binaries = {}
        for method, folder in (('tetrahedron', 'four-direction-cells'), ('coupled-faces', 'coupled-direction-cells')):
            if method in interval_methods:
                binary = work / folder
                subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                                '-fno-sanitize-recover=all', HERE.parent / folder / 'check.cpp',
                                '-o', binary], check=True)
                binaries[method] = binary
        tasks = [('source', row, binaries.get('tetrahedron'), binaries.get('coupled-faces')) for row in kernels]
        tasks.extend(('word', row) for row in terminals)
        with ProcessPoolExecutor(workers) as pool:
            for _ in pool.map(check_leaf, tasks):
                pass
        print(f'Checked {len(kernels)} archived restrictions and {len(terminals)} terminal frames.', flush=True)
        candidates = surviving_orders(ROOT, expected, work, workers=workers)
        if {label:len(frames) for label, frames in candidates.items()} != expected:
            raise ValueError('Unexpected projection census')

        # Global reversal preserves the shape and complements all 35 determinants.
        complement = (1 << 35) - 1
        marked = {(shape, word) for shape, words in archive['strengthen'].items() for word in words}
        seen = set()
        with (work/'frames').open('w') as stream:
            for label, frames in candidates.items():
                for shape, word in sorted(frames):
                    if word & 1:
                        word ^= complement
                    frame = (label, shape, word)
                    if frame in exterior_words:
                        if not impossible_upgraded(upgrade(shape, word), word):
                            raise ValueError(f'Exterior count does not exclude {frame}')
                        exterior_seen.add(frame)
                        continue
                    if (shape, word) in marked:
                        seen.add((shape, word))
                        shape = upgrade(shape, word)
                    if frame in inferred:
                        inferred_seen.add(frame)
                        shape = upgrade_exterior(upgrade(shape, word), word)
                    print(label, shape, word, file=stream)
        if inferred_seen != inferred:
            raise ValueError('Exterior width table contains an absent frame')
        if exterior_seen != exterior_words:
            raise ValueError('Exterior table contains an absent frame')
        if seen != marked:
            raise ValueError('Width-upgrade table contains an absent frame')

        with (work/'kernels').open('w') as stream:
            for reference in kernels:
                print(*half.record_key(reference), file=stream)
            for shape, word, *_ in terminals:
                print(shape, word, file=stream)
        binary = work/'cover'
        subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                        TWO/'cover.cpp','-o',binary], check=True)
        output = subprocess.check_output([binary,work/'kernels',work/'frames'], text=True)
        totals = dict(tuple(map(int, line.split())) for line in output.splitlines())
        for label, _, _ in exterior_seen:
            totals[label] = totals.get(label, 0) + 1
        if totals != expected:
            raise ValueError('Incomplete two-pair coverage')
        for label, count in sorted(totals.items()):
            print(f'Two-pair class {label} excludes all {count} projected frames.', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
