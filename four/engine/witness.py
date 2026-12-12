"""Exact dichotomy from a cap containing at least one point of the set."""
from fractions import Fraction
import exact as E

def add_bound(bounds, normal, value):
    result = dict(bounds)
    normal = tuple(normal)
    result[normal] = min(result.get(normal, value), value)
    return result

def permitted(rows, bounds):
    return all(tuple(row[:3]) in bounds and bounds[tuple(row[:3])] <= row[3] for row in rows)

def branches(node, allowed):
    # Either all of X lies on the low side or at least one point y is on the high side.
    normal = tuple(node['normal'])
    c = node['threshold']
    assert len(normal) == 3 and any(normal)
    assert permitted(node['poly'], allowed)
    low = add_bound(allowed, normal, c)
    cap = E.body(node['poly'] + [[*(-x for x in normal), -c]])
    vertices = {p for face in cap.values() for p in face}
    assert len(vertices) >= 4
    high = dict(allowed)
    for *direction, claimed in node['proofs']:
        support = max(Fraction(E.dot(direction, p), p[3]) for p in vertices)
        displacement = E.ceilroot(E.S**2 * sum(x*x for x in direction))
        assert support + displacement <= claimed
        high = add_bound(high, direction, claimed)
    return low, high
