"""Exclude a four-clique and a five-cycle as the whole strict conflict graph."""
from itertools import combinations
from pathlib import Path
import json
from check_ten_conflicts import boxes, polynomial_data


def clique_and_cycle(edges):
    assert len(edges)==11
    degree=[sum(i in edge for edge in edges) for i in range(9)]
    four=[i for i,k in enumerate(degree) if k==3]
    five=[i for i,k in enumerate(degree) if k==2]
    assert len(four)==4 and len(five)==5
    assert all(edge in edges for edge in combinations(four,2))
    # Every remaining vertex has degree two within the remaining five.
    # A simple 2-regular graph on five vertices is a single cycle.
    return 'K4 plus C5'


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cycle_component.json').read_text())
    _,domains=polynomial_data(data,clique_and_cycle)
    for i,domain in enumerate(domains):
        print('Edge type',i,boxes(*domain),flush=True)
