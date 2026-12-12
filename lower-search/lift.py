"""Lift a graph-colouring refutation by choosing copies separately on different branches.

The input uses the finite-witness JSON format in witnesses/. The output is a sparse
graph and an initial realization. Coincident copies can then be moved independently.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist, pdist

def lift(document, colours, seed, copy_limit=240):
    rng = np.random.default_rng(seed)
    integer_points = document['points']
    points = np.array(integer_points, dtype=float)
    points /= max(pdist(points))
    n = len(points)
    copies = [[i] for i in range(n)]
    positions = list(points)
    edges = set()
    critical = document['critical_squared']
    neighbours = [{j for j, y in enumerate(integer_points)
                   if sum((a-b)**2 for a,b in zip(x,y)) >= critical}
                  for x in integer_points]
    distances = cdist(points,points)
    probability = [0, .07, .2, .48][seed % 4]
    locked = rng.random(n) < rng.uniform(.05,.65)
    noise = 10**rng.uniform(-4,-1.4)

    def choose(v, assigned, representatives):
        if len(copies[v]) == 1 and len(positions) < copy_limit and not locked[v]:
            if rng.random() < probability:
                copies[v].append(len(positions))
                positions.append(points[v])
        copy = int(rng.choice(copies[v]))
        blockers = {}
        for w in neighbours[v] & assigned.keys():
            blockers.setdefault(assigned[w],[]).append(w)
        for choices in blockers.values():
            w = max(choices,key=lambda j: distances[v,j] + noise*rng.random())
            edges.add(tuple(sorted((copy,representatives[w]))))
        return copy, sorted(set(range(colours)) - blockers.keys())

    def visit(node, assigned, representatives):
        forced, v, children = node
        for w in forced:
            representatives[w], allowed = choose(w,assigned,representatives)
            assert len(allowed) == 1
            assigned[w] = allowed[0]
        selected, allowed = choose(v,assigned,representatives)
        assert len(allowed) == len(children)
        for colour, child in zip(allowed,children):
            visit(child,{**assigned,v:colour},{**representatives,v:selected})

    clique = document['clique']
    edges.update(tuple(sorted(e)) for e in combinations(clique,2))
    visit(document['refutation'], dict(zip(clique,range(colours))), {v:v for v in clique})
    used = sorted({v for e in edges for v in e})
    index = {v:i for i,v in enumerate(used)}
    return np.array(positions)[used], {(index[i],index[j]) for i,j in edges}

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--colours',type=int,default=4)
    parser.add_argument('--seed',type=int,default=21)
    parser.add_argument('--optimize',action='store_true',help='Optimize the three-dimensional embedding')
    args = parser.parse_args()
    with args.certificate.open() as f:
        points, edges = lift(json.load(f),args.colours,args.seed)
    if args.optimize:
        from search import optimize, arrays
        mask = np.array([tuple(e) in edges for e in arrays(points)[0]])
        points = optimize(points,mask,65)
    with args.output.open('x') as f:
        json.dump({'points':points.tolist(),'edges':sorted(edges)},f)
