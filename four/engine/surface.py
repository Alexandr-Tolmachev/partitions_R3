"""Verify the added slab dichotomies, all rational surface data and the combined bound."""
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
import gzip
import json
import sys
import exact as E

def source_rows(certificate):
    """Relax algebraic right-hand sides outwards to the integer grid."""
    upper = {}
    for row in certificate['target']['halfspaces']:
        coeffs = {1: Fraction(row[3])}
        for index, radicand in ((4, 2), (5, 3)):
            if len(row) > index:
                coeffs[radicand] = coeffs.get(radicand, 0) + Fraction(row[index])
        if len(row) > 6:
            for key, value in row[6].items():
                q = int(key)
                coeffs[q] = coeffs.get(q, 0) + Fraction(value)
        rhs = Fraction(0)
        scale = 10**40
        for q, coeff in coeffs.items():
            floor_root = E.isqrt(q * scale * scale)
            round_up = floor_root**2 < q * scale**2 and coeff > 0
            rhs += coeff * Fraction(floor_root + int(round_up), scale)
        normal = tuple(row[:3])
        rhs *= E.S
        rounded = -(-rhs.numerator // rhs.denominator)
        upper[normal] = min(rounded, upper.get(normal, rounded))
    return upper

def check(node, allowed, parts=4):
    if 'normal' in node:
        from witness import branches
        assert len(node['children']) == 2
        results = [check(child, bounds, parts)
                   for child, bounds in zip(node['children'], branches(node, allowed))]
        return max(d for d, n in results), sum(n for d, n in results)
    if 'chords' in node:
        import lens
        return check(node['child'], lens.apply(node, allowed), parts)
    if 'u' in node:
        normal = tuple(node['u'])
        threshold = node['c']
        assert len(normal) == 3 and any(normal) and len(node['children']) == 2
        results = []
        for sign, child in zip((1, -1), node['children']):
            direction = tuple(sign * x for x in normal)
            bound = sign * threshold + E.width_half(normal)
            branch = dict(allowed)
            branch[direction] = min(branch.get(direction, bound), bound)
            results.append(check(child, branch, parts))
        return max(d for d, n in results), sum(n for d, n in results)

    rows = node['rows']
    for *normal, bound in rows:
        assert tuple(normal) in allowed and allowed[tuple(normal)] <= bound
    faces = E.body(rows)
    assert len(faces) >= 4
    if node.get('mesh') == 1:
        from mesh import boundary
        return E.check_surface(*boundary(faces), node, parts), 1
    return E.check_leaf(faces, node, parts), 1
