"""Verify the obstruction to covering the whole polytope O_2 by four small sets."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

from independent_lower import colourable

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'transfer' / 'atlas'))
import check_atlas as atlas


def main():
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    witness = json.loads((ROOT / 'four' / 'o2-witness.json').read_bytes())
    scale = witness['scale']
    critical = witness['critical_squared']
    points = [tuple(p) for p in witness['points']]
    assert type(scale) is int and scale == 1000 and critical == 899169
    assert len(set(points)) == len(points) == 36
    assert all(len(p) == 3 and all(type(v) is int for v in p) for p in points)

    body = json.loads((atlas.HERE / 'body' / 'o2.json').read_bytes())
    rows = atlas.tree.cert_body(body['target']['halfspaces'])
    assert rows == atlas.octant_case(2) and len(rows) == 19
    for normal, offset in rows.items():
        for point in points:
            projection = Fraction(sum(x*y for x,y in zip(normal, point)), scale)
            assert atlas.tree.le({1: projection}, offset)

    at_least = [0] * len(points)
    above = [0] * len(points)
    diameter_squared = 0
    for i, j in combinations(range(len(points)), 2):
        squared = sum((x-y)**2 for x, y in zip(points[i], points[j]))
        diameter_squared = max(diameter_squared, squared)
        for graph, has_edge in ((at_least, squared >= critical), (above, squared > critical)):
            if has_edge:
                graph[i] |= 1 << j
                graph[j] |= 1 << i
    assert diameter_squared == 1523955 > scale**2
    assert sum(row.bit_count() for row in at_least) == 2*251
    assert not colourable(at_least, 4)
    assert colourable(above, 4)
    assert Fraction(critical, scale**2) > Fraction('0.94824')**2
    print('PASS 36 points inside O_2. Their optimal four-part diameter is sqrt(899169)/1000 > 0.94824.')


if __name__ == '__main__':
    main()
