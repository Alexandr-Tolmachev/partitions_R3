"""Cross-check ball coverage on the entire arrangement of six bisector planes."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transfer" / "atlas"))
import check_atlas as atlas


def det(u, v, w):
    return (u[0] * (v[1]*w[2] - v[2]*w[1])
            - u[1] * (v[0]*w[2] - v[2]*w[0])
            + u[2] * (v[0]*w[1] - v[1]*w[0]))


def verify_body(rows, centres, scale):
    planes = list(rows)
    for u, v in combinations(centres, 2):
        normal = tuple(2 * scale * (b - a) for a, b in zip(u, v))
        planes.append((*normal, sum(b*b - a*a for a, b in zip(u, v))))

    worst = Fraction(0)
    for first, second, third in combinations(planes, 3):
        x, y, z, offset = zip(first, second, third)
        denominator = det(x, y, z)
        if denominator == 0:
            continue
        point = (det(offset, y, z), det(x, offset, z), det(x, y, offset))
        if denominator < 0:
            point = tuple(-coord for coord in point)
            denominator = -denominator
        if any(sum(a*v for a, v in zip(row[:3], point)) > row[3]*denominator for row in rows):
            continue
        nearest = min(sum((scale*v - denominator*a)**2 for v, a in zip(point, centre))
                      for centre in centres)
        worst = max(worst, Fraction(nearest, (scale * denominator)**2))
    return worst


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    data = json.loads((HERE / "centres.json").read_bytes())
    worst = Fraction(0)
    for name, path in atlas.check_enclosures().items():
        rows = atlas.bound_rows(json.loads(path.read_bytes()))
        worst = max(worst, verify_body(rows, data["centres"][name], data["scale"]))
    assert worst == Fraction(1422762168654248965229265501, 5705400262810000000000000000)
    print(f"PASS complete bisector arrangements; squared radius {worst}")


if __name__ == "__main__":
    main()
