"""Check the four-ball cover by enumerating the vertices of each Voronoi cell."""
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transfer" / "atlas"))
import check_atlas as atlas

SQUARED_RADIUS = Fraction(1422762168654248965229265501, 5705400262810000000000000000)


def check_sign_classes():
    axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    diagonals = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    normals = axes + diagonals
    sign_choices = set()
    for first, negative_suffix in product((1, -1), range(4)):
        signs = [first] + [1] * (3 - negative_suffix) + [-1] * negative_suffix
        oriented = axes + tuple(tuple(s * v for v in u) for s, u in zip(signs, diagonals))
        for perm in permutations(range(3)):
            for flips in product((-1, 1), repeat=3):
                image = {tuple(flips[j] * u[perm[j]] for j in range(3)) for u in oriented}
                sign_choices.add(tuple(u in image for u in normals))
    assert len(sign_choices) == 2 ** len(normals)


def bisector(a, b, scale):
    # Keep points at least as close to a/scale as to b/scale.
    normal = [2 * scale * (v - u) for u, v in zip(a, b)]
    offset = sum(v*v - u*u for u, v in zip(a, b))
    return (*normal, offset)


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    data = json.loads((HERE / "centres.json").read_bytes())
    scale = data["scale"]
    assert type(scale) is int and scale == 10**7
    check_sign_classes()
    leaves = atlas.check_enclosures()
    assert set(leaves) == set(data["centres"])
    worst = Fraction(0)
    for name, path in leaves.items():
        centres = data["centres"][name]
        assert len(centres) == 4 and len(set(map(tuple, centres))) == 4
        assert all(len(a) == 3 and all(type(v) is int for v in a) for a in centres)
        rows = atlas.bound_rows(json.loads(path.read_bytes()))
        for a in centres:
            cell = rows + [bisector(a, b, scale) for b in centres if a != b]
            vertices = atlas.affine.cell_vertices(cell)
            assert vertices, (name, a)
            farthest = max(atlas.affine.squared((*a, scale), v) for v in vertices)
            worst = max(worst, farthest)
    assert worst == SQUARED_RADIUS < Fraction("0.49938")**2 < Fraction(1, 4)
    print(f"PASS 128 sign choices, 11 enclosures, 44 Voronoi cells; squared radius {worst}")


if __name__ == "__main__":
    main()
