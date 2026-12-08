"""Shard a fixed certified conflict graph by the first selected leaf."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from checker import bits, exclusion_summary, load, read_geometry, replay_clique, require
from discover import clique_search


def geometry_digest(document):
    geometry = {key: document[key] for key in ('format', 'axes', 'threshold', 'cover', 'conflicts')}
    geometry.update((key, document[key]) for key in ('forbidden', 'near_direction', 'canonical_pivot',
                                                     'distinct_directions', 'reflect_conflicts',
                                                     'maximum_pivot', 'pivot_conflicts')
                    if key in document)
    return sha256(json.dumps(geometry, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def remaining_after(graph, first):
    if graph.maximum:
        return graph.include(first, graph.all)
    prior = (1 << (first + 1)) - 1
    if graph.required is not None:
        prior &= graph.required
    later = graph.all & ~prior
    return graph.include(first, later)


def shard_vertices(graph):
    """Order the vertices that can be the first selected pivot."""
    return tuple(range(len(graph.leaves))) if graph.required is None else tuple(bits(graph.required))


def find_shard(document, start, stop):
    _, axes, graph = read_geometry(document)
    vertices = shard_vertices(graph)
    require(0 <= start < stop <= len(vertices), 'Shard range outside the pivot order')
    proofs = []
    for first in vertices[start:stop]:
        clique, proof = clique_search(graph, axes-2, remaining_after(graph, first), 1 << first,
                                      fixed_pivot=first if graph.maximum else None)
        if clique is not None:
            return [graph.leaves[first], *clique], None
        proofs.append(proof)
    return None, {'geometry_sha256': geometry_digest(document), 'start': start, 'stop': stop, 'proofs': proofs}


def replay_shards(document, shards):
    threshold, axes, graph = read_geometry(document)
    digest = geometry_digest(document)
    vertices = shard_vertices(graph)
    covered = 0
    for shard in sorted(shards, key=lambda item: item['start']):
        require(shard.keys() == {'geometry_sha256', 'start', 'stop', 'proofs'}, 'Malformed shard')
        require(shard['geometry_sha256'] == digest, 'Wrong geometry for shard')
        start, stop = shard['start'], shard['stop']
        require(type(start) is int and type(stop) is int and covered == start < stop <= len(vertices),
                'Shard ranges have a gap, overlap, or invalid bound')
        proofs = shard['proofs']
        require(isinstance(proofs, list) and len(proofs) == stop-start, 'Incomplete shard proof')
        for first, proof in zip(vertices[start:stop], proofs):
            replay_clique(graph, axes-2, proof, remaining_after(graph, first), 1 << first,
                          fixed_pivot=first if graph.maximum else None)
        covered = stop
    require(covered == len(vertices), 'Missing shard coverage')
    return threshold, axes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('geometry', type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', nargs='*', type=Path)
    mode.add_argument('--range', nargs=2, type=int)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--octagon-insertion', action='store_true', help='require geometry for the nine-axis theorem')
    args = parser.parse_args()
    geometry = load(args.geometry)
    if args.check is not None:
        threshold, axes = replay_shards(geometry, map(load, args.check))
        print(exclusion_summary(geometry, threshold, axes, args.octagon_insertion))
        return
    if args.output is None:
        parser.error('--range requires --output')
    clique, shard = find_shard(geometry, *args.range)
    if shard is None:
        print(json.dumps({'result': 'unresolved', 'candidate': clique}))
        raise SystemExit(1)
    with args.output.open('x') as stream:
        json.dump(shard, stream, separators=(',', ':'), sort_keys=True)


if __name__ == '__main__':
    main()
