"""Replay exact cover, pair exclusions, and clique bounds without search or a solver."""

import argparse
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import bernstein
import interval
from cone import excludes_cones
from inverse_four import verify_inverse_four
from pivot import EULER_CUTOFF, canonical_pivot_box, direction_dot_bounds, pivot_mask, validate_pivot_threshold
from matching import verify_hall
from model import Box, Threshold, clears
from projection import verify_projection
from transport import transport_conflict


FORMAT = 'anchored-tangent-axes-v1'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(encoded):
    require(isinstance(encoded, list) and len(encoded) == 2
            and all(type(n) is int for n in encoded) and encoded[1] > 0, 'Invalid rational')
    return Q(*encoded)


def threshold_of(encoded):
    return Threshold(None if encoded == 'octagon' else rational(encoded))


def pivot_cutoff(document):
    if 'near_direction' not in document:
        return None
    encoded = document['near_direction']
    return EULER_CUTOFF if encoded is True else rational(encoded)


def canonical_pivot_flag(document, cutoff):
    if 'canonical_pivot' not in document:
        return False
    require(document['canonical_pivot'] is True and cutoff is not None and cutoff > Q(1, 3),
            'Canonical pivot signs require a certified close direction pair')
    return True


def reflected_conflicts_flag(document):
    if 'reflect_conflicts' not in document:
        return False
    require(document['reflect_conflicts'] is True, 'Invalid reflection flag')
    return True


def maximum_pivot_flag(document):
    if 'maximum_pivot' not in document:
        return False
    require(document['maximum_pivot'] is True and document.get('canonical_pivot') is True,
            'A maximum pivot requires canonical close-pair selection')
    return True


def require_octagon_theorem(threshold, count):
    require(count == 9 and (threshold.distance is None or Threshold(None).violates(threshold.square, 1)),
            'Certificate does not imply the nine-axis octagon theorem')


def distinct_directions(document, threshold):
    if 'distinct_directions' not in document:
        return False
    require(document['distinct_directions'] is True and threshold.distance is not None
            and Threshold(None).violates(threshold.square, 1),
            'Distinct-direction certificates require a rational clearance strictly below the octagonal clearance')
    return True


def exclusion_summary(document, threshold, count, octagon=False):
    if octagon:
        require_octagon_theorem(threshold, count)
        return 'Excluded nine tangent axes at the octagonal clearance.'
    label = 'the octagonal clearance' if threshold.distance is None else str(threshold.distance)
    directions = ' with pairwise distinct directions' if distinct_directions(document, threshold) else ''
    return f'Excluded {count} tangent axes{directions} at clearance {label}.'


def replay_pair(first, second, threshold, proof, anchored=False, distinct=False):
    require(isinstance(proof, dict), 'Missing pair proof')
    if proof.keys() == {'anchor_clip', 'proof'}:
        require(anchored and first is not None and second is not None,
                'Clipped boxes require two axes that clear the anchor')
        left, right = (interval.clip_to_anchor(box, threshold, proof['anchor_clip']) for box in (first, second))
        replay_pair(left, right, threshold, proof['proof'], anchored=True, distinct=distinct)
        return
    if proof.keys() == {'split', 'children'}:
        side, axis = proof['split']
        require(type(side) is int and side in (0, 1), 'Invalid product split side')
        selected = (first, second)[side]
        require(selected is not None, 'Cannot split the fixed anchor')
        children = selected.children(axis)
        require(isinstance(proof['children'], list) and len(proof['children']) == 2,
                'Incomplete product split')
        for child, child_proof in zip(children, proof['children']):
            left, right = (child, second) if side == 0 else (first, child)
            replay_pair(left, right, threshold, child_proof, anchored=anchored, distinct=distinct)
        return

    require(proof.keys() in ({'test', 'bound'}, {'test', 'bound', 'parameters'}), 'Invalid pair proof')
    method, bound = proof['test'], proof['bound']
    if method == 'skew':
        require(distinct and bound == 'relative', 'A skew-only bound requires distinct directions')
    if method == 'point':
        parameters = proof.get('parameters')
        require(isinstance(parameters, list) and len(parameters) == 2,
                'Missing fixed-point parameters')
        parameters = tuple(map(rational, parameters))
    else:
        require('parameters' not in proof, 'Unexpected fixed-point parameters')
        parameters = ()
    if bound == 'diameter':
        valid = method == 'chord' and first is not None and first == second and interval.excludes_diameter(first, threshold)
    else:
        backend = {'interval': interval.excludes, 'cartesian': interval.excludes_cartesian,
                   'relative': interval.excludes_relative,
                   'cone': excludes_cones,
                   'ball': interval.excludes_ball, 'bernstein': bernstein.excludes}.get(bound)
        require(backend is not None, 'Unknown enclosure method')
        valid = backend(first, second, threshold, method, parameters)
    require(valid, 'Pair proof does not establish a strict conflict')


def replay_product(boxes, threshold, proof, distinct=False):
    """Verify an exclusion for a product of boxes, conditional on the fixed anchor."""
    require(isinstance(proof, dict), 'Malformed product proof')
    if proof.keys() == {'anchor_clip', 'proof'}:
        clipped = tuple(interval.clip_to_anchor(box, threshold, proof['anchor_clip']) for box in boxes)
        replay_product(clipped, threshold, proof['proof'], distinct)
        return
    if proof.keys() == {'joint_clip', 'proof'}:
        clipped = interval.clip_product(boxes, threshold, proof['joint_clip'])
        replay_product(clipped, threshold, proof['proof'], distinct)
        return
    if proof.keys() == {'projection'}:
        require(verify_projection(boxes, threshold, proof['projection']), 'Weighted projection does not exclude the product')
        return
    if proof.keys() == {'transport'}:
        pole = proof['transport']
        require(isinstance(pole, list) and len(pole) == 3
                and transport_conflict(boxes, threshold, tuple(map(rational, pole))),
                'Spherical transport does not exclude the product')
        return
    if proof.keys() == {'hall'}:
        require(verify_hall(boxes, threshold, proof['hall']), 'Reflected matching does not exclude the product')
        return
    if proof.keys() == {'inverse_four'}:
        require(verify_inverse_four(boxes, threshold, proof['inverse_four'], distinct),
                'Reflected four-set does not exclude the product')
        return
    if proof.keys() == {'split', 'children'}:
        index, axis = proof['split']
        require(type(index) is int and 0 <= index < len(boxes), 'Invalid product coordinate')
        children = boxes[index].children(axis)
        require(isinstance(proof['children'], list) and len(proof['children']) == 2,
                'Incomplete product split')
        for child, child_proof in zip(children, proof['children']):
            replay_product(boxes[:index] + (child,) + boxes[index+1:], threshold, child_proof, distinct)
        return
    require(proof.keys() == {'pair', 'proof'}, 'Malformed product conflict')
    a, b = proof['pair']
    require(type(a) is int and type(b) is int and -1 <= a < b < len(boxes), 'Invalid product endpoints')
    replay_pair(None if a < 0 else boxes[a], boxes[b], threshold, proof['proof'], anchored=True, distinct=distinct)


def replay_pivot_conflict(boxes, proof, reverse_fourth):
    """Exclude a marked pivot if another pair is strictly closer in direction."""
    require(isinstance(proof, dict) and proof.keys() == {'closer_pair'}, 'Invalid maximum-pivot proof')
    indices = proof['closer_pair']
    require(isinstance(indices, list) and len(indices) == 2 and all(type(i) is int for i in indices)
            and -1 <= indices[0] < indices[1] < len(boxes), 'Invalid closer direction pair')
    pivot = canonical_pivot_box(boxes[0], reverse_fourth)
    require(pivot is not None, 'Maximum-pivot proof has no canonical pivot box')
    framed = (None, pivot, *boxes[1:])
    lower = direction_dot_bounds(*(framed[i+1] for i in indices))[0]
    upper = direction_dot_bounds(None, pivot)[1]
    require(lower > upper, 'The closer pair is not certified to exceed the pivot')


def replay_cover(cover, threshold):
    require(isinstance(cover, dict), 'Missing chart cover')
    boxes, leaves = {}, []

    def visit(key, box):
        record = cover.get(key)
        require(isinstance(record, dict) and len(record) == 1, f'Missing or malformed cover node {key}')
        boxes[key] = box
        if 'split' in record:
            for bit, child in enumerate(box.children(record['split'])):
                visit(key + str(bit), child)
        elif 'reverse' in record:
            # For q=(a,b,c,d), (-c,-d,a,b) preserves p and negates u.
            # Normalizing the fixed entry to +1 maps roots 2 and 3 onto
            # roots 0 and 1, respectively, by signed coordinate permutations.
            require(key in ('2', '3') and record['reverse'] == str(box.chart - 2),
                    'Invalid axis reversal in chart cover')
        elif 'anchor' in record:
            replay_pair(None, box, threshold, record['anchor'])
        else:
            require('self' in record, f'Unknown cover node type at {key}')
            replay_pair(box, box, threshold, record['self'])
            leaves.append(key)

    for chart in range(4):
        visit(str(chart), Box.root(chart))
    require(boxes.keys() == cover.keys(), 'Unreachable nodes in the chart cover')
    return boxes, leaves


def bits(mask):
    while mask:
        lowest = mask & -mask
        yield lowest.bit_length() - 1
        mask ^= lowest


def box_reflections(boxes):
    """Map existing nodes to their images under the nonidentity diagonal isometries."""
    keys = {box: key for key, box in boxes.items()}
    return tuple({key: keys.get(box.reflected(x, z)) for key, box in boxes.items()}
                 for x, z in ((-1, 1), (1, -1), (-1, -1)))


class ConflictGraph:
    """The leaf graph with explicit certified exclusions between ancestor boxes."""

    def __init__(self, leaves, conflicts=(), forbidden=(), required=None, reflections=(),
                 maximum=False, pivot_conflicts=()):
        self.leaves = tuple(leaves)
        self.indices = {key: i for i, key in enumerate(self.leaves)}
        self.all = (1 << len(leaves)) - 1
        self.excluded = defaultdict(set)
        self.forbidden = defaultdict(set)
        self.required = required
        self.reflections = reflections
        self.maximum = maximum
        self.pivot_conflicts = defaultdict(set)
        for a, b in conflicts:
            self.add(a, b)
        for members in forbidden:
            self.forbid(members)
        for pivot, others in pivot_conflicts:
            self.forbid_pivot(pivot, others)

    def images(self, members):
        yield members
        for reflection in self.reflections:
            image = tuple(reflection[key] for key in members)
            if None not in image:
                yield tuple(sorted(image))

    def add(self, a, b):
        added = []
        for left, right in self.images((a, b)):
            if right not in self.excluded[left]:
                self.excluded[left].add(right)
                self.excluded[right].add(left)
                added.append((left, right))
        if added:
            self.incompatible.cache_clear()
        return added

    def forbid(self, members):
        added = []
        for image in self.images(members):
            if image not in self.forbidden[image[0]]:
                for key in image:
                    self.forbidden[key].add(image)
                added.append(image)
        return added

    def products(self):
        return sorted({members for entries in self.forbidden.values() for members in entries})

    def forbid_pivot(self, pivot, others):
        for key in others:
            self.pivot_conflicts[key].add((pivot, others))

    def pivot_products(self):
        return sorted({product for entries in self.pivot_conflicts.values() for product in entries})

    @lru_cache(maxsize=16384)
    def descendants(self, key):
        # The default leaf order is traversal order, so every subtree's
        # leaves are contiguous. No adjacency storage is needed here.
        start = bisect_left(self.leaves, key)
        end = bisect_left(self.leaves, key + '2', lo=start)
        return ((1 << (end - start)) - 1) << start

    @lru_cache(maxsize=8192)
    def incompatible(self, vertex):
        key = self.leaves[vertex]
        mask = 0
        for depth in range(1, len(key) + 1):
            for other in self.excluded.get(key[:depth], ()):
                mask |= self.descendants(other)
        return mask & ~(1 << vertex)

    def include(self, vertex, candidates, selected=0):
        chosen = 1 << vertex
        allowed = candidates & ~(chosen | self.incompatible(vertex))
        if not self.forbidden:
            return allowed
        selected |= chosen
        leaf = self.leaves[vertex]
        for depth in range(1, len(leaf) + 1):
            for members in self.forbidden.get(leaf[:depth], ()):
                missing = [self.descendants(key) for key in members if not selected & self.descendants(key)]
                if len(missing) == 1:
                    allowed &= ~missing[0]
        return allowed

    def available_pivots(self, selected, fixed=None):
        possible = self.required
        if fixed is not None:
            possible &= 1 << fixed
        if not self.pivot_conflicts:
            return possible
        for vertex in bits(selected):
            leaf = self.leaves[vertex]
            for depth in range(1, len(leaf)+1):
                for pivot, others in self.pivot_conflicts.get(leaf[:depth], ()):
                    if possible & self.descendants(pivot) and all(selected & self.descendants(key) for key in others):
                        possible &= ~self.descendants(pivot)
        return possible

    def permits_pivot(self, selected, candidates=0, fixed=None):
        return self.required is None or bool(self.available_pivots(selected, fixed) & (selected | candidates))


def replay_clique(graph, need, proof, candidates=None, selected=0, fixed_pivot=None):
    def visit(candidates, remaining, node, selected):
        if node == {'no_pivot': True}:
            require(not graph.permits_pivot(selected, candidates if remaining else 0, fixed_pivot),
                    'A pivot branch still permits a close direction pair')
            return
        require(remaining > 0, 'A proof branch reaches the forbidden clique size')
        require(isinstance(node, dict) and node.keys() in ({'colors'}, {'try', 'colors'}),
                'Malformed clique proof')
        for chosen, child in node.get('try', ()):
            vertex = graph.indices.get(chosen)
            require(vertex is not None and candidates & (1 << vertex), 'Invalid include/exclude branch')
            visit(graph.include(vertex, candidates, selected), remaining - 1, child, selected | (1 << vertex))
            candidates ^= 1 << vertex

        colors = node['colors']
        require(isinstance(colors, list) and len(colors) < remaining, 'Color bound does not close the branch')
        for color in colors:
            require(isinstance(color, list) and color, 'Invalid color class')
            allowed = candidates
            for key in color:
                vertex = graph.indices.get(key)
                require(vertex is not None and allowed & (1 << vertex), 'Improper coloring or repeated vertex')
                candidates ^= 1 << vertex
                allowed &= graph.incompatible(vertex)
        require(candidates == 0, 'Coloring leaves candidates uncovered')

    visit(graph.all if candidates is None else candidates, need, proof, selected)


def read_geometry(document, include_boxes=False):
    require(document['format'] == FORMAT, 'Unsupported certificate format')
    count = document['axes']
    require(type(count) is int and count >= 2, 'Invalid axis count')
    threshold = threshold_of(document['threshold'])
    distinct = distinct_directions(document, threshold)
    reflected = reflected_conflicts_flag(document)
    maximum = maximum_pivot_flag(document)
    cutoff = pivot_cutoff(document)
    canonical = canonical_pivot_flag(document, cutoff)
    boxes, leaves = replay_cover(document['cover'], threshold)
    require(isinstance(document['conflicts'], list), 'Malformed conflict archive')
    conflicts = set()
    for a, b, proof in document['conflicts']:
        require(a in boxes and b in boxes and a < b and (a, b) not in conflicts,
                'Unknown endpoints, unordered endpoints, or duplicate conflict')
        replay_pair(boxes[a], boxes[b], threshold, proof, anchored=True, distinct=distinct)
        conflicts.add((a, b))
    forbidden = set()
    for record in document.get('forbidden', ()):
        keys, proof = record
        require(isinstance(keys, list) and 2 <= len(keys) < count and all(key in boxes for key in keys),
                'Invalid product box identifiers')
        members = tuple(keys)
        require(all(a < b and not b.startswith(a) for a, b in zip(members, members[1:]))
                and members not in forbidden, 'Overlapping subtrees or duplicate product exclusion')
        replay_product(tuple(boxes[key] for key in members), threshold, proof, distinct)
        forbidden.add(members)
    reverse_fourth = document['cover']['3'] == {'reverse': '1'}
    pivot_conflicts = set()
    require('pivot_conflicts' not in document or maximum, 'Maximum-pivot conflicts require their selection rule')
    for pivot, others, proof in document.get('pivot_conflicts', ()):
        require(isinstance(others, list) and 1 <= len(others) <= count - 2 and pivot in boxes
                and all(key in boxes for key in others) and others == sorted(others),
                'Invalid maximum-pivot conflict boxes')
        members = sorted((pivot, *others))
        require(all(not b.startswith(a) for a, b in zip(members, members[1:])),
                'Maximum-pivot conflict subtrees overlap')
        product = pivot, tuple(others)
        require(product not in pivot_conflicts, 'Duplicate maximum-pivot conflict')
        replay_pivot_conflict(tuple(boxes[key] for key in (pivot, *others)), proof, reverse_fourth)
        pivot_conflicts.add(product)
    required = None
    if cutoff is not None:
        validate_pivot_threshold(threshold, count, cutoff)
        required = pivot_mask(leaves, boxes, cutoff, canonical, reverse_fourth)
    reflections = box_reflections(boxes) if reflected else ()
    result = (threshold, count, ConflictGraph(leaves, conflicts, forbidden, required, reflections, maximum, pivot_conflicts))
    return result + (boxes,) if include_boxes else result


def replay(document):
    require(document.keys() - {'forbidden', 'near_direction', 'canonical_pivot', 'distinct_directions',
                               'reflect_conflicts', 'maximum_pivot', 'pivot_conflicts'}
            == {'format', 'axes', 'threshold', 'cover', 'conflicts', 'clique'},
            'Malformed certificate manifest')
    threshold, count, graph = read_geometry(document)
    replay_clique(graph, count - 1, document['clique'])
    return threshold, count


def unique_object(items):
    result = dict(items)
    require(len(result) == len(items), 'Duplicate JSON keys')
    return result


def load(path):
    with path.open() as stream:
        return json.load(stream, object_pairs_hook=unique_object)


def replay_octagon_witness(document):
    quaternions = document['quaternions']
    require(isinstance(quaternions, list) and len(quaternions) == 9, 'Expected nine quaternions')
    for quaternion in quaternions:
        require(isinstance(quaternion, list) and len(quaternion) == 4
                and all(type(x) is int for x in quaternion) and any(quaternion), 'Invalid integer quaternion')
    require(all(clears(a, b, Threshold(None)) for a, b in combinations(quaternions, 2)),
            'The witness fails the exact octagonal clearance')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--octagon-insertion', action='store_true', help='require a certificate for the nine-axis theorem')
    mode.add_argument('--geometry-only', action='store_true', help='verify a chart cover and its conflict archive')
    mode.add_argument('--witness', action='store_true', help='check nine integer quaternions at the octagonal clearance')
    args = parser.parse_args()
    document = load(args.certificate)
    if args.witness:
        replay_octagon_witness(document)
        print('Verified nine tangent axes at the octagonal clearance.')
        return
    if args.geometry_only:
        read_geometry(document)
        print('Verified the chart cover and geometric conflicts.')
        return
    threshold, count = replay(document)
    print(exclusion_summary(document, threshold, count, args.octagon_insertion))


if __name__ == '__main__':
    main()
