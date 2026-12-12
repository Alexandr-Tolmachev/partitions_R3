"""Support cuts from the two endpoints of a unit chord of a constant-width body."""
from fractions import Fraction
from math import isqrt
import exact as E

def squared(vector):
    return sum(x*x for x in vector)

def midpoint_rows(rows, u):
    # Coordinates are multiplied by S. The extra grid unit makes any feasible
    # midpoint an interior feasible point before intersecting the bounding cube.
    q = squared(u)
    assert q > 0
    out = []
    for a, b, c, h in rows:
        dot = a*u[0] + b*u[1] + c*u[2]
        floor_offset = isqrt((E.S*dot)**2 // (4*q))
        out.append((a, b, c, h - floor_offset + 1))
    return out

def support_offset(n, u):
    """Outward integer bound for S times the support function of the unit lens."""
    q = squared(u)
    t = abs(sum(a*b for a, b in zip(n, u)))
    b = squared(n)
    if 4*t*t >= b*q:
        return E.ceilroot(E.S**2*b) - isqrt((E.S*t)**2 // (4*q))
    numerator = 3*E.S**2*(b*q-t*t)
    denominator = 4*q
    floor = isqrt(numerator // denominator)
    return floor if floor*floor*denominator == numerator else floor+1

def apply(node, allowed):
    rows = node['poly']
    for *a, h in rows:
        assert tuple(a) in allowed and allowed[tuple(a)] <= h
    bounds = dict(allowed)
    for group in node['chords']:
        u = group['u']
        faces = E.body(midpoint_rows(rows, u))
        vertices = {p for face in faces.values() for p in face}
        assert len(vertices) >= 4
        for *n, h in group['cuts']:
            maximum = max(Fraction(E.dot(n, p), p[3]) for p in vertices)
            assert maximum + support_offset(n, u) <= h
            bounds[tuple(n)] = min(bounds.get(tuple(n), h), h)
    return bounds
