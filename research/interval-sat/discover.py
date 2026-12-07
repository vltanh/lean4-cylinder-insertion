"""Discover replayable interval exclusions using a lazy anchored clique search."""

import argparse
from collections import Counter, OrderedDict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, islice
import json
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import perf_counter, process_time

import bernstein
from checker import (
    FORMAT, ConflictGraph, bits, box_reflections, distinct_directions, load, maximum_pivot_flag, pivot_cutoff, read_geometry,
    reflected_conflicts_flag, replay, require, threshold_of,
)
from cone import excludes_cones
import interval
from inverse_four import suggest_inverse_four
from matching import suggest_hall
from model import ANCHOR, Box, closest_parameters
from pivot import CUTOFF, canonical_pivot_box, direction_dot_bounds, pivot_mask, validate_pivot_threshold
from projection import suggest_projection
from sat import IncrementalClique
from transport import suggest_transport


def encode(value):
    return [value.numerator, value.denominator]


def peak_kib():
    proc_status = Path('/proc/self/status')
    if proc_status.is_file():
        for line in proc_status.read_text().splitlines():
            if line.startswith('VmHWM:'):
                return int(line.split()[1])
    return getrusage(RUSAGE_SELF).ru_maxrss


def relative_test(first, second, threshold, distinct=False):
    methods = ('chord', 'clearance', 'skew') if distinct else ('chord', 'clearance')
    for method in methods:
        if interval.excludes_relative(first, second, threshold, method):
            return {'test': method, 'bound': 'relative'}
    return None


def pair_test(first, second, threshold, effort=0, subdivide=0, distinct=False):
    relative = relative_test(first, second, threshold, distinct)
    if relative is not None:
        return relative
    for bound, test in (('ball', interval.excludes_ball), ('cartesian', interval.excludes_cartesian)):
        if test(first, second, threshold, 'chord'):
            return {'test': 'chord', 'bound': bound}

    if interval.excludes(first, second, threshold, 'cross'):
        return {'test': 'cross', 'bound': 'interval'}
    center = tuple(ANCHOR if box is None else box.center() for box in (first, second))
    parameters = tuple(a.limit_denominator(256) for a in closest_parameters(*center))
    if any(parameters):
        for bound, test in (('ball', interval.excludes_ball), ('cartesian', interval.excludes_cartesian)):
            if test(first, second, threshold, 'point', parameters):
                return {'test': 'point', 'bound': bound, 'parameters': list(map(encode, parameters))}

    if effort:
        for method in ('chord', 'cross', 'point'):
            if method == 'point' and not any(parameters):
                continue
            args = parameters if method == 'point' else ()
            limit = 1024 if first is None else 20000
            if bernstein.excludes(first, second, threshold, method, args, limit=limit):
                proof = {'test': method, 'bound': 'bernstein'}
                if args:
                    proof['parameters'] = list(map(encode, args))
                return proof
    if subdivide:
        boxes = (first, second)
        side, axis = max(((i, j) for i, box in enumerate(boxes) if box is not None for j in range(3)),
                         key=lambda pair: boxes[pair[0]].intervals[pair[1]][1] - boxes[pair[0]].intervals[pair[1]][0])
        proofs = []
        for child in boxes[side].children(axis):
            pair = (child, second) if side == 0 else (first, child)
            proof = pair_test(*pair, threshold, effort, subdivide-1, distinct)
            if proof is None:
                return None
            proofs.append(proof)
        return {'split': [side, axis], 'children': proofs}
    return None


def split_axis(box):
    return max(range(3), key=lambda i: box.intervals[i][1]-box.intervals[i][0])


def product_test(boxes, threshold, depth, distinct=False):
    """Exclude a product by bisecting together and allowing different pair conflicts in its children."""
    pairs = tuple(combinations(range(-1, len(boxes)), 2))

    @lru_cache(maxsize=None)
    def test(first, second):
        return pair_test(first, second, threshold, distinct=distinct)

    def visit(current, remaining):
        for a, b in pairs:
            proof = test(None if a == -1 else current[a], current[b])
            if proof is not None:
                return {'pair': [a, b], 'proof': proof}
        if remaining == 0:
            return None
        axes = tuple(map(split_axis, current))
        index = max(range(len(current)), key=lambda i: current[i].intervals[axes[i]][1] - current[i].intervals[axes[i]][0])
        axis = axes[index]
        proofs = []
        for child in current[index].children(axis):
            proof = visit(current[:index] + (child,) + current[index+1:], remaining-1)
            if proof is None:
                return None
            proofs.append(proof)
        return {'split': [index, axis], 'children': proofs}

    return visit(boxes, depth)


def joint_clip_test(boxes, threshold, steps, distinct):
    clipped = interval.clip_product(boxes, threshold, steps)
    if clipped != boxes:
        proof = product_test(clipped, threshold, 0, distinct)
        if proof is not None:
            return {'joint_clip': steps, 'proof': proof}
    return None


class Forest:
    def __init__(self, threshold, depth, axis_reversal=False):
        self.threshold = threshold
        self.boxes = {}
        self.records = {}
        self.active = set()
        for chart in range(4):
            key, box = str(chart), Box.root(chart)
            if axis_reversal and chart >= 2:
                self.boxes[key] = box
                self.records[key] = {'reverse': str(chart - 2)}
            else:
                self.visit(key, box, depth)

    def visit(self, key, box, target_depth):
        self.boxes[key] = box
        # Against the anchor the quaternion coordinate squares vary
        # independently. The relative bounds attain their branch maxima.
        conflict = relative_test(None, box, self.threshold)
        if conflict:
            self.records[key] = {'anchor': conflict}
            return
        if len(key) > target_depth and interval.excludes_diameter(box, self.threshold):
            self.active.add(key)
            self.records[key] = {'self': {'test': 'chord', 'bound': 'diameter'}}
        else:
            self.split(key, target_depth)

    def split(self, key, target_depth=0):
        box = self.boxes[key]
        axis = split_axis(box)
        self.active.discard(key)
        self.records[key] = {'split': axis}
        for bit, child in enumerate(box.children(axis)):
            self.visit(key + str(bit), child, target_depth)


def greedy_candidate(graph, need, candidates, selected, reverse=False, fixed_pivot=None):
    clique = []
    while candidates and len(clique) < need:
        pool = candidates
        if not graph.permits_pivot(selected, fixed=fixed_pivot):
            pool &= graph.available_pivots(selected, fixed_pivot)
        if not pool:
            return None
        chosen = pool if reverse else pool & -pool
        vertex = chosen.bit_length() - 1
        clique.append(vertex)
        candidates = graph.include(vertex, candidates, selected)
        selected |= 1 << vertex
    return clique if len(clique) == need and graph.permits_pivot(selected, fixed=fixed_pivot) else None


def color_order(graph, candidates):
    """Return independent sets, in greedy coloring order."""
    while candidates:
        allowed = candidates
        color = []
        while allowed:
            vertex = (allowed & -allowed).bit_length() - 1
            color.append(vertex)
            candidates ^= 1 << vertex
            allowed &= graph.incompatible(vertex)
        yield color


def clique_search(graph, need, candidates=None, selected=0, fixed_pivot=None):
    """Return a clique or an independently replayable upper bound."""
    def visit(candidates, remaining, selected):
        if not graph.permits_pivot(selected, candidates if remaining else 0, fixed_pivot):
            return None, {'no_pivot': True}
        if remaining == 0:
            return [], None
        greedy = greedy_candidate(graph, remaining, candidates, selected, fixed_pivot=fixed_pivot)
        if greedy is None:
            greedy = greedy_candidate(graph, remaining, candidates, selected, reverse=True, fixed_pivot=fixed_pivot)
        if greedy is not None:
            return greedy, None
        colors = list(color_order(graph, candidates))
        branches = []
        while len(colors) >= remaining:
            for vertex in reversed(colors.pop()):
                clique, proof = visit(graph.include(vertex, candidates, selected), remaining - 1,
                                      selected | (1 << vertex))
                if clique is not None:
                    return [vertex] + clique, None
                branches.append([graph.leaves[vertex], proof])
                candidates ^= 1 << vertex
        certificate = {'colors': [[graph.leaves[vertex] for vertex in color] for color in colors]}
        if branches:
            certificate['try'] = branches
        return None, certificate

    clique, proof = visit(graph.all if candidates is None else candidates, need, selected)
    if clique and graph.maximum and not selected:
        mask = sum(1 << vertex for vertex in clique)
        pivot = next(bits(mask & graph.available_pivots(mask, fixed_pivot)))
        clique.remove(pivot)
        clique.insert(0, pivot)
    return ([graph.leaves[vertex] for vertex in clique], None) if clique is not None else (None, proof)


class Search:
    def __init__(self, threshold_label, axes, depth, effort, axis_reversal=False, subdivide=0, near_direction=False,
                 clip=0, cone=False, distinct=False, canonical=False, reflect=False, maximum=False):
        self.threshold_label = threshold_label
        self.threshold = threshold_of(threshold_label)
        self.axes = axes
        self.effort = effort
        self.subdivide = subdivide
        self.canonical_pivot = canonical or maximum
        self.anchor_selection = encode(CUTOFF) if near_direction or self.canonical_pivot else None
        self.reflect_conflicts = reflect
        self.maximum_pivot = maximum
        self.clip = clip
        self.cone = cone
        self.distinct = distinct and distinct_directions({'distinct_directions': True}, self.threshold)
        if self.anchor_selection is not None:
            validate_pivot_threshold(self.threshold, axes)
        self.forest = Forest(self.threshold, depth, axis_reversal)
        self.conflicts = {}
        self.forbidden = {}
        self.pivot_conflicts = {}
        self.attempts = OrderedDict()
        self.stats = Counter()

    @classmethod
    def resume(cls, document, effort, subdivide=0, near_direction=False, clip=0, cone=False, distinct=False,
               canonical=False, reflect=False, maximum=False):
        threshold, axes, graph, boxes = read_geometry(document, include_boxes=True)
        search = object.__new__(cls)
        search.threshold, search.threshold_label = threshold, document['threshold']
        search.axes, search.effort = axes, effort
        search.subdivide = subdivide
        search.anchor_selection = encode(CUTOFF) if near_direction else document.get('near_direction')
        search.maximum_pivot = maximum or maximum_pivot_flag(document)
        search.canonical_pivot = canonical or search.maximum_pivot or document.get('canonical_pivot', False)
        search.reflect_conflicts = reflect or reflected_conflicts_flag(document)
        if search.canonical_pivot and search.anchor_selection is None:
            search.anchor_selection = encode(CUTOFF)
        search.clip = clip
        search.cone = cone
        search.distinct = distinct_directions({'distinct_directions': True} if distinct else document, threshold)
        if near_direction or (search.canonical_pivot and 'near_direction' not in document):
            validate_pivot_threshold(threshold, axes)
        search.forest = object.__new__(Forest)
        search.forest.boxes, search.forest.records = boxes, document['cover']
        search.forest.active = set(graph.leaves)
        search.forest.threshold = threshold
        search.conflicts = {(a, b): proof for a, b, proof in document['conflicts']}
        search.forbidden = {tuple(members): proof for members, proof in document.get('forbidden', ())}
        search.pivot_conflicts = {(pivot, tuple(others)): proof for pivot, others, proof in document.get('pivot_conflicts', ())}
        search.attempts = OrderedDict()
        stats = document['search_counters']
        require(isinstance(stats, dict) and all(type(value) is int and value >= 0 for value in stats.values()),
                'Malformed checkpoint counters')
        search.stats = Counter(stats)
        return search

    def graph(self):
        leaves = sorted(self.forest.active)
        required = None
        if self.anchor_selection is not None:
            cutoff = pivot_cutoff({'near_direction': self.anchor_selection})
            required = pivot_mask(leaves, self.forest.boxes, cutoff, self.canonical_pivot,
                                  self.forest.records['3'] == {'reverse': '1'})
        reflections = box_reflections(self.forest.boxes) if self.reflect_conflicts else ()
        return ConflictGraph(leaves, self.conflicts, self.forbidden, required, reflections,
                             self.maximum_pivot, self.pivot_conflicts)

    def maximum_pivot_cut(self, pivot_key, others):
        boxes = self.forest.boxes
        pivot = canonical_pivot_box(boxes[pivot_key], self.forest.records['3'] == {'reverse': '1'})
        upper = direction_dot_bounds(None, pivot)[1]
        frames = [(None, None), (pivot_key, pivot), *((key, boxes[key]) for key in sorted(others))]
        for (left, first), (right, second) in combinations(frames, 2):
            if direction_dot_bounds(first, second)[0] > upper:
                members = tuple(key for key in (left, right) if key is not None and key != pivot_key)
                order = (None, pivot_key, *members)
                return members, {'closer_pair': [order.index(left)-1, order.index(right)-1]}
        return None

    def trimmed_test(self, boxes, oracle):
        if not self.clip:
            return oracle(boxes)
        clipped = tuple(interval.clip_to_anchor(box, self.threshold, self.clip) for box in boxes)
        proof = oracle(clipped)
        if proof is not None and clipped != boxes:
            return {'anchor_clip': self.clip, 'proof': proof}
        return proof

    def pair_oracle(self, boxes):
        proof = pair_test(*boxes, self.threshold, self.effort, self.subdivide, self.distinct)
        if proof is None and self.cone and excludes_cones(*boxes, self.threshold, 'clearance'):
            return {'test': 'clearance', 'bound': 'cone'}
        return proof

    def inverse_four_oracle(self, keys):
        boxes = tuple(self.forest.boxes[key] for key in keys)
        clipped = tuple(interval.clip_to_anchor(box, self.threshold, self.clip) for box in boxes) if self.clip else boxes
        cut = suggest_inverse_four(clipped, self.threshold, self.distinct)
        if cut is None:
            return None
        indices, proof = cut
        if any(clipped[i] != boxes[i] for i in indices):
            proof = {'anchor_clip': self.clip, 'proof': proof}
        return tuple(keys[i] for i in indices), proof

    def joint_clip_oracle(self, keys, steps):
        def test(members):
            boxes = tuple(self.forest.boxes[key] for key in members)
            return joint_clip_test(boxes, self.threshold, steps, self.distinct)

        proof = test(keys)
        if proof is None:
            return None
        members = keys
        for key in keys:
            if len(members) == 2:
                break
            trial = tuple(member for member in members if member != key)
            smaller = test(trial)
            if smaller is not None:
                members, proof = trial, smaller
        for i in range(len(members)):
            while len(members[i]) > 1:
                trial = members[:i] + (members[i][:-1],) + members[i+1:]
                if any(a >= b or b.startswith(a) for a, b in zip(trial, trial[1:])):
                    break
                broader = test(trial)
                if broader is None:
                    break
                members, proof = trial, broader
                self.stats['joint_clip_ancestor_levels'] += 1
        return members, proof

    def test(self, a, b):
        key = tuple(sorted((a, b)))
        if key in self.conflicts:
            return self.conflicts[key]
        if key not in self.attempts:
            first, second = (self.forest.boxes[name] for name in key)
            self.stats['pair_tests'] += 1
            self.attempts[key] = self.trimmed_test((first, second), self.pair_oracle)
            if len(self.attempts) > 32768:
                self.attempts.popitem(last=False)
        else:
            self.attempts.move_to_end(key)
        return self.attempts[key]

    def promote(self, a, b, proof):
        """Find a certified ancestor product containing the rejected pair."""
        for side in (0, 1):
            pair = [a, b]
            while len(pair[side]) > 1:
                pair[side] = pair[side][:-1]
                if pair[0] == pair[1]:
                    break
                parent_proof = self.test(*pair)
                if parent_proof is None:
                    break
                a, b = pair
                proof = parent_proof
        return (*sorted((a, b)), proof)

    def insert_conflict(self, graph, a, b, proof, solver):
        self.conflicts[a, b] = proof
        added = graph.add(a, b)
        if solver is not None:
            for pair in added:
                solver.encoding.pair(*pair)

    def probe_regions(self, graph, key, budget, solver):
        """Try inexpensive relative bounds against whole subtrees near a candidate."""
        vertex = graph.indices[key]
        unknown = graph.include(vertex, graph.all)
        stack = ['3', '2', '1', '0']
        root_box = self.forest.boxes[key]
        while stack and budget > 0:
            other = stack.pop()
            mask = unknown & graph.descendants(other)
            if not mask:
                continue
            a, b = sorted((key, other))
            other_box = self.forest.boxes[other]
            first, second = (root_box, other_box) if a == key else (other_box, root_box)
            proof = self.trimmed_test((first, second), lambda boxes: relative_test(*boxes, self.threshold, self.distinct))
            self.stats['region_probes'] += 1
            budget -= 1
            if proof is not None:
                self.insert_conflict(graph, a, b, proof, solver)
                unknown &= ~mask
            elif 'split' in self.forest.records[other]:
                stack.append(other + '1')
                stack.append(other + '0')

    def run(self, rounds, fair_every, progress, probe_budget=0, triple_depth=0, uniform=False, dual=False,
            transport=False, checkpoint=None, sat=False, hall=False, inverse_four=False, joint_clip=0):
        graph = self.graph()
        solver = IncrementalClique(graph, self.axes-1) if sat else None

        def pick_candidate():
            return (solver.candidate(), None) if solver is not None else clique_search(graph, self.axes-1)

        def record_product(keys, proof):
            self.forbidden[keys] = proof
            added = graph.forbid(keys)
            if solver is not None:
                for product in added:
                    solver.encoding.forbid(product)

        for iteration in range(rounds):
            clique, proof = pick_candidate()
            self.stats['clique_searches'] += 1
            if clique is None:
                return None, proof
            if checkpoint is not None:
                checkpoint(iteration, clique)
            self.stats['candidates'] += 1

            rejected = False
            if self.maximum_pivot:
                pivot = clique[0]
                self.stats['maximum_pivot_tests'] += 1
                cut = self.maximum_pivot_cut(pivot, clique[1:])
                if cut is not None:
                    members, proof = cut
                    self.pivot_conflicts[pivot, members] = proof
                    graph.forbid_pivot(pivot, members)
                    if solver is not None:
                        solver.encoding.forbid_pivot(pivot, members)
                    self.stats['maximum_pivot_exclusions'] += 1
                    rejected = True
            if not rejected:
                for a, b in combinations(clique, 2):
                    conflict = self.test(a, b)
                    if conflict is not None:
                        a, b, conflict = self.promote(a, b, conflict)
                        self.insert_conflict(graph, a, b, conflict, solver)
                        rejected = True

            if probe_budget and rejected:
                root = clique[(self.stats['candidates'] - 1) % len(clique)]
                self.probe_regions(graph, root, probe_budget, solver)

            if inverse_four and not rejected and len(clique) >= 3:
                self.stats['inverse_four_tests'] += 1
                cut = self.inverse_four_oracle(tuple(sorted(clique)))
                if cut is not None:
                    record_product(*cut)
                    self.stats['inverse_four_exclusions'] += 1
                    rejected = True

            if triple_depth and not rejected:
                ordered = sorted(clique, key=lambda node: (len(node), node))
                for triple in islice(combinations(ordered, 3), 4):
                    keys = tuple(sorted(triple))
                    proof = self.trimmed_test(tuple(self.forest.boxes[key] for key in keys),
                                              lambda boxes: product_test(boxes, self.threshold, triple_depth, self.distinct))
                    self.stats['product_tests'] += 1
                    if proof is not None:
                        record_product(keys, proof)
                        rejected = True
                        break

            if joint_clip and not rejected and len(clique) >= 2:
                self.stats['joint_clip_tests'] += 1
                cut = self.joint_clip_oracle(tuple(sorted(clique)), joint_clip)
                if cut is not None:
                    record_product(*cut)
                    self.stats['joint_clip_exclusions'] += 1
                    rejected = True

            if (dual or transport or hall) and not rejected and len(clique) >= 2:
                keys = tuple(sorted(clique))
                boxes = tuple(self.forest.boxes[key] for key in keys)
                proof = None
                # Transport requires the complete nine-axis product; an
                # exclusion does not apply to a smaller configuration.
                if transport and len(keys) == 8 and self.axes == 9:
                    proof = self.trimmed_test(boxes, lambda clipped: suggest_transport(clipped, self.threshold))
                    self.stats['transport_tests'] += 1
                if hall and proof is None and len(keys) == 8 and self.axes == 9:
                    proof = self.trimmed_test(boxes, lambda clipped: suggest_hall(clipped, self.threshold))
                    self.stats['hall_tests'] += 1
                if dual and proof is None:
                    proof = self.trimmed_test(boxes, lambda clipped: suggest_projection(clipped, self.threshold))
                    self.stats['projection_tests'] += 1
                if proof is not None:
                    record_product(keys, proof)
                    rejected = True

            # A uniform run exhausts the current finite graph before any
            # refinement, unless an entire candidate survives the oracle.
            refine_level = not rejected if uniform else self.stats['candidates'] % fair_every == 0
            if refine_level and self.forest.active:
                level = min(map(len, self.forest.active))
                shallow = sorted(key for key in self.forest.active if len(key) == level)
                for key in shallow:
                    self.forest.split(key)
                self.stats['fair_splits'] += len(shallow)
            elif not rejected:
                key = min(clique, key=lambda node: (len(node), node))
                self.forest.split(key)
                self.stats['candidate_splits'] += 1
            if refine_level or not rejected:
                graph = self.graph()
                if solver is not None:
                    solver.close()
                    solver = IncrementalClique(graph, self.axes-1)

            if progress and (iteration + 1) % progress == 0:
                print(json.dumps(self.metrics()), flush=True)

        return pick_candidate()

    def document(self, proof):
        document = {'format': FORMAT, 'axes': self.axes, 'threshold': self.threshold_label,
                    'cover': self.forest.records, 'conflicts': [[a, b, p] for (a, b), p in sorted(self.conflicts.items())],
                    'clique': proof}
        if self.forbidden:
            document['forbidden'] = [[list(keys), p] for keys, p in sorted(self.forbidden.items())]
        if self.anchor_selection is not None:
            document['near_direction'] = self.anchor_selection
        if self.canonical_pivot:
            document['canonical_pivot'] = True
        if self.reflect_conflicts:
            document['reflect_conflicts'] = True
        if self.maximum_pivot:
            document['maximum_pivot'] = True
        if self.pivot_conflicts:
            document['pivot_conflicts'] = [[pivot, list(others), proof]
                                           for (pivot, others), proof in sorted(self.pivot_conflicts.items())]
        if self.distinct:
            document['distinct_directions'] = True
        return document

    def write_checkpoint(self, path, candidate):
        checkpoint = self.document(None)
        checkpoint['search_counters'] = dict(self.stats)
        checkpoint['candidate'] = candidate
        with path.open('x') as stream:
            json.dump(checkpoint, stream, sort_keys=True, separators=(',', ':'))

    def metrics(self):
        kinds = Counter(next(iter(proof)) for proof in self.forest.records.values())
        anchor = Counter(f"{proof['test']}/{proof['bound']}" for record in self.forest.records.values()
                         if (proof := record.get('anchor')) is not None)
        pair = Counter('anchor clipping' if 'anchor_clip' in proof else
                       'subdivision' if 'split' in proof else f"{proof['test']}/{proof['bound']}"
                       for proof in self.conflicts.values())
        return dict(self.stats, retained=kinds['self'], pruned=kinds['anchor'], splits=kinds['split'],
                    depth=max(map(len, self.forest.records))-1, anchor_exclusions=dict(anchor), products=len(self.forbidden),
                    pair_exclusions=dict(pair))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('threshold', nargs='?', help='a rational clearance such as 153/200, or octagon')
    parser.add_argument('--axes', type=int, default=9)
    parser.add_argument('--depth', type=int, default=0, help='minimum starting depth of surviving boxes')
    parser.add_argument('--rounds', type=int, default=10000)
    parser.add_argument('--fair-every', type=int, default=500)
    parser.add_argument('--uniform', action='store_true', help='exhaust each mesh until a candidate survives exact tests')
    parser.add_argument('--bernstein', action='store_true')
    parser.add_argument('--axis-reversal', action='store_true', help='identify the two orientations of each line')
    parser.add_argument('--progress', type=int, default=0)
    parser.add_argument('--probe', type=int, default=0, help='test this many extra ancestor products after a rejection')
    parser.add_argument('--subdivide', type=int, default=0, help='depth limit for exact pair-product refinement')
    parser.add_argument('--triple-depth', type=int, default=0, help='depth limit for exact three-box exclusions')
    parser.add_argument('--dual', action='store_true', help='propose weighted projection cuts using SciPy')
    parser.add_argument('--transport', action='store_true', help='try spherical transport cuts on full nine-axis candidates')
    parser.add_argument('--sat', action='store_true', help='find candidates using incremental PySAT')
    parser.add_argument('--hall', action='store_true', help='try reflected matching cuts on full nine-axis candidates')
    parser.add_argument('--inverse-four', action='store_true', help='try reflected four-set cuts on unresolved candidates')
    parser.add_argument('--near-direction', action='store_true', help='anchor at a certified close direction pair')
    parser.add_argument('--canonical-pivot', action='store_true', help='fix the signs of the close pivot by symmetry')
    parser.add_argument('--maximum-pivot', action='store_true', help='select a closest direction pair as the anchor and pivot')
    parser.add_argument('--reflect-conflicts', action='store_true',
                        help='reuse each exclusion under the diagonal isometries of the anchor')
    parser.add_argument('--distinct-directions', action='store_true',
                        help='require pairwise nonparallel axes at a rational clearance below the octagonal clearance')
    parser.add_argument('--clip', type=int, default=0, help='exact bisection steps to trim anchor-conflicting slabs')
    parser.add_argument('--joint-clip', type=int, default=0,
                        help='exact bisection steps to trim each candidate box against the other boxes')
    parser.add_argument('--cone', action='store_true', help='try relative-quaternion cone bounds on unresolved pairs')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--resume', type=Path, help='replay and continue a validated checkpoint')
    parser.add_argument('--checkpoint', type=Path, help='write the exact search state to a new file if unresolved')
    parser.add_argument('--checkpoint-every', type=int, default=0, help='write numbered snapshots during the run')
    args = parser.parse_args()
    if (args.axes < 2 or min(args.depth, args.probe, args.subdivide, args.triple_depth,
                            args.checkpoint_every, args.clip, args.joint_clip) < 0
            or min(args.rounds, args.fair_every) < 1):
        parser.error('Invalid search bounds')
    if args.checkpoint_every and args.checkpoint is None:
        parser.error('--checkpoint-every requires --checkpoint')
    started, cpu_started = perf_counter(), process_time()
    if args.resume:
        if args.threshold is not None or args.depth or args.axis_reversal:
            parser.error('The checkpoint fixes the threshold and starting cover')
        search = Search.resume(load(args.resume), args.bernstein, args.subdivide, args.near_direction, args.clip,
                               args.cone, args.distinct_directions, args.canonical_pivot, args.reflect_conflicts,
                               args.maximum_pivot)
    else:
        if args.threshold is None:
            parser.error('Supply a threshold or --resume')
        threshold = args.threshold if args.threshold == 'octagon' else encode(Q(args.threshold))
        search = Search(threshold, args.axes, args.depth, args.bernstein, args.axis_reversal, args.subdivide,
                        args.near_direction, args.clip, args.cone, args.distinct_directions, args.canonical_pivot,
                        args.reflect_conflicts, args.maximum_pivot)
    initial = search.metrics()

    def snapshot(iteration, clique):
        if iteration and iteration % args.checkpoint_every == 0:
            path = args.checkpoint.with_name(f'{args.checkpoint.stem}.{search.stats["candidates"]}{args.checkpoint.suffix}')
            search.write_checkpoint(path, clique)

    candidate, proof = search.run(args.rounds, args.fair_every, args.progress, args.probe, args.triple_depth,
                                  args.uniform, args.dual, args.transport, snapshot if args.checkpoint_every else None,
                                  args.sat, args.hall, args.inverse_four, args.joint_clip)
    metrics = dict(search.metrics(), initial=initial, cpu_seconds=process_time()-cpu_started,
                   wall_seconds=perf_counter()-started)
    if proof is not None:
        document = search.document(proof)
        replay_started = perf_counter()
        replay(document)
        payload = json.dumps(document, sort_keys=True, separators=(',', ':')) + '\n'
        if args.output:
            with args.output.open('x') as file:
                file.write(payload)
        metrics.update(result='excluded', certificate_bytes=len(payload), replay_seconds=perf_counter()-replay_started)
    else:
        result = 'solver_reported_unsat' if candidate is None else 'unresolved'
        metrics.update(result=result, candidate=candidate)
        if args.checkpoint:
            search.write_checkpoint(args.checkpoint, candidate)
            metrics['checkpoint_bytes'] = args.checkpoint.stat().st_size
    metrics['peak_kib'] = peak_kib()
    print(json.dumps(metrics, sort_keys=True))


if __name__ == '__main__':
    main()
