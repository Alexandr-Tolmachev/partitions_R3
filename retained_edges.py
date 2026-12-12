"""Reconstruct the retained-edge example in Section 2 from the 145-point certificate."""
from itertools import combinations
import json
from pathlib import Path

from independent_lower import colourable


def retained_edges_example():
    data = json.loads((Path(__file__).resolve().parent / "witnesses/lower145.json").read_bytes())
    points = data["points"]
    long_edges = [(i, j) for i, j in combinations(range(len(points)), 2)
                  if sum((a-b)**2 for a, b in zip(points[i], points[j])) >= data["critical_squared"]]
    neighbours = [set() for _ in points]
    for i, j in long_edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
    clique = data["clique"]
    retained = {tuple(sorted(pair)) for pair in combinations(clique, 2)}

    def available(v, fixed):
        blockers = {}
        for w in sorted(neighbours[v].intersection(fixed)):
            blockers.setdefault(fixed[w], w)
        for w in blockers.values():
            retained.add(tuple(sorted((v, w))))
        return sorted(set(range(4)) - blockers.keys())

    def visit(node, fixed):
        forced, split, children = node
        for v in forced:
            colour, = available(v, fixed)
            fixed[v] = colour
        choices = available(split, fixed)
        assert len(choices) == len(children)
        for colour, child in zip(choices, children):
            visit(child, {**fixed, split: colour})

    visit(data["refutation"], {v: c for c, v in enumerate(clique)})
    assert (len(retained), len(long_edges)) == (2084, 4083)
    adjacency = [0] * len(points)
    for i, j in retained:
        adjacency[i] |= 1 << j
        adjacency[j] |= 1 << i
    assert not colourable(adjacency, 4)
    print("PASS 2084 retained edges out of 4083 still rule out a four-colouring.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    retained_edges_example()
