"""Discover replayable interval exclusions using a lazy anchored clique search."""

import argparse
from collections import Counter, OrderedDict
from fractions import Fraction as Q
import json
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import perf_counter, process_time

import bernstein
from checker import FORMAT, ConflictGraph, load, read_geometry, replay, require, threshold_of
import interval
from model import ANCHOR, Box, closest_parameters


def encode(value):
    return [value.numerator, value.denominator]


def pair_test(first, second, threshold, effort=0):
    for method in ('chord', 'cross'):
        if interval.excludes_relative(first, second, threshold, method):
            return {'test': method, 'bound': 'relative'}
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
    return None


def split_axis(box):
    return max(range(3), key=lambda i: box.intervals[i][1]-box.intervals[i][0])


class Forest:
    def __init__(self, threshold, depth, effort, axis_reversal=False):
        self.threshold = threshold
        self.effort = effort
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
        # Near the root the enclosures are too wide for the costly tests.
        if len(key) > 3:
            conflict = pair_test(None, box, self.threshold, self.effort if len(key) > 6 else 0)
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


def greedy_candidate(graph, need, candidates):
    clique = []
    while candidates and len(clique) < need:
        vertex = (candidates & -candidates).bit_length() - 1
        clique.append(vertex)
        candidates = graph.include(vertex, candidates)
    return clique if len(clique) == need else None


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


def clique_search(graph, need, candidates=None):
    """Return a clique or an independently replayable upper bound."""
    def visit(candidates, remaining):
        if remaining == 0:
            return [], None
        greedy = greedy_candidate(graph, remaining, candidates)
        if greedy is not None:
            return greedy, None
        colors = list(color_order(graph, candidates))
        branches = []
        while len(colors) >= remaining:
            for vertex in reversed(colors.pop()):
                clique, proof = visit(graph.include(vertex, candidates), remaining - 1)
                if clique is not None:
                    return [vertex] + clique, None
                branches.append([graph.leaves[vertex], proof])
                candidates ^= 1 << vertex
        certificate = {'colors': [[graph.leaves[vertex] for vertex in color] for color in colors]}
        if branches:
            certificate['try'] = branches
        return None, certificate

    clique, proof = visit(graph.all if candidates is None else candidates, need)
    return ([graph.leaves[vertex] for vertex in clique], None) if clique is not None else (None, proof)


class Search:
    def __init__(self, threshold_label, axes, depth, effort, axis_reversal=False):
        self.threshold_label = threshold_label
        self.threshold = threshold_of(threshold_label)
        self.axes = axes
        self.effort = effort
        self.forest = Forest(self.threshold, depth, effort, axis_reversal)
        self.conflicts = {}
        self.attempts = OrderedDict()
        self.stats = Counter()

    @classmethod
    def resume(cls, document, effort):
        threshold, axes, graph, boxes = read_geometry(document, include_boxes=True)
        search = object.__new__(cls)
        search.threshold, search.threshold_label = threshold, document['threshold']
        search.axes, search.effort = axes, effort
        search.forest = object.__new__(Forest)
        search.forest.boxes, search.forest.records = boxes, document['cover']
        search.forest.active = set(graph.leaves)
        search.forest.threshold, search.forest.effort = threshold, effort
        search.conflicts = {(a, b): proof for a, b, proof in document['conflicts']}
        search.attempts = OrderedDict()
        stats = document['search_counters']
        require(isinstance(stats, dict) and all(type(value) is int and value >= 0 for value in stats.values()),
                'Malformed checkpoint counters')
        search.stats = Counter(stats)
        return search

    def test(self, a, b):
        key = tuple(sorted((a, b)))
        if key in self.conflicts:
            return self.conflicts[key]
        if key not in self.attempts:
            first, second = (self.forest.boxes[name] for name in key)
            self.stats['pair_tests'] += 1
            self.attempts[key] = pair_test(first, second, self.threshold, self.effort)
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

    def run(self, rounds, fair_every, progress):
        graph = ConflictGraph(sorted(self.forest.active), self.conflicts)
        for iteration in range(rounds):
            clique, proof = clique_search(graph, self.axes - 1)
            self.stats['clique_searches'] += 1
            if clique is None:
                return None, proof
            self.stats['candidates'] += 1

            pairs = ((a, b) for i, a in enumerate(clique) for b in clique[i+1:])
            rejected = False
            for a, b in pairs:
                conflict = self.test(a, b)
                if conflict is not None:
                    a, b, conflict = self.promote(a, b, conflict)
                    self.conflicts[a, b] = conflict
                    graph.add(a, b)
                    rejected = True

            if self.stats['candidates'] % fair_every == 0 and self.forest.active:
                level = min(map(len, self.forest.active))
                shallow = sorted(key for key in self.forest.active if len(key) == level)
                for key in shallow:
                    self.forest.split(key)
                self.stats['fair_splits'] += len(shallow)
                graph = ConflictGraph(sorted(self.forest.active), self.conflicts)
            elif not rejected:
                key = min(clique, key=lambda node: (len(node), node))
                self.forest.split(key)
                self.stats['candidate_splits'] += 1
                graph = ConflictGraph(sorted(self.forest.active), self.conflicts)

            if progress and (iteration + 1) % progress == 0:
                print(json.dumps(self.metrics()), flush=True)

        return clique_search(graph, self.axes - 1)

    def document(self, proof):
        return {'format': FORMAT, 'axes': self.axes, 'threshold': self.threshold_label,
                'cover': self.forest.records, 'conflicts': [[a, b, p] for (a, b), p in sorted(self.conflicts.items())],
                'clique': proof}

    def metrics(self):
        kinds = Counter(next(iter(proof)) for proof in self.forest.records.values())
        anchor = Counter(record['anchor']['bound'] for record in self.forest.records.values() if 'anchor' in record)
        pair = Counter(proof['bound'] for proof in self.conflicts.values())
        return dict(self.stats, retained=kinds['self'], pruned=kinds['anchor'], splits=kinds['split'],
                    depth=max(map(len, self.forest.records))-1, anchor_exclusions=dict(anchor),
                    pair_exclusions=dict(pair))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('threshold', nargs='?', help='a rational clearance such as 153/200, or octagon')
    parser.add_argument('--axes', type=int, default=9)
    parser.add_argument('--depth', type=int, default=0, help='minimum starting depth of surviving boxes')
    parser.add_argument('--rounds', type=int, default=10000)
    parser.add_argument('--fair-every', type=int, default=500)
    parser.add_argument('--bernstein', action='store_true')
    parser.add_argument('--axis-reversal', action='store_true', help='identify the two orientations of each line')
    parser.add_argument('--progress', type=int, default=0)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--resume', type=Path, help='replay and continue a validated checkpoint')
    parser.add_argument('--checkpoint', type=Path, help='write the exact search state to a new file if unresolved')
    args = parser.parse_args()
    if args.axes < 2 or args.depth < 0 or min(args.rounds, args.fair_every) < 1:
        parser.error('Invalid search bounds')
    started, cpu_started = perf_counter(), process_time()
    if args.resume:
        if args.threshold is not None or args.depth or args.axis_reversal:
            parser.error('The checkpoint fixes the threshold and starting cover')
        search = Search.resume(load(args.resume), args.bernstein)
    else:
        if args.threshold is None:
            parser.error('Supply a threshold or --resume')
        threshold = args.threshold if args.threshold == 'octagon' else encode(Q(args.threshold))
        search = Search(threshold, args.axes, args.depth, args.bernstein, args.axis_reversal)
    initial = search.metrics()
    candidate, proof = search.run(args.rounds, args.fair_every, args.progress)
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
        metrics.update(result='unresolved', candidate=candidate)
        if args.checkpoint:
            checkpoint = search.document(None)
            checkpoint['search_counters'] = dict(search.stats)
            checkpoint['candidate'] = candidate
            with args.checkpoint.open('x') as file:
                json.dump(checkpoint, file, sort_keys=True, separators=(',', ':'))
            metrics['checkpoint_bytes'] = args.checkpoint.stat().st_size
    metrics['peak_kib'] = getrusage(RUSAGE_SELF).ru_maxrss
    print(json.dumps(metrics, sort_keys=True))


if __name__ == '__main__':
    main()
