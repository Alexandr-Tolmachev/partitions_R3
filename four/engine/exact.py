"""Exact three-dimensional clipping and the four-colour surface certificate.

A vertex (x, y, z, w), w > 0, has physical coordinates (x, y, z)/(w*S).
A row (a, b, c, h) imposes (a, b, c) dot physical_position <= h/S.
"""
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd, isqrt, lcm

S = 200_000_000
G = 100_000_000

def dot(normal, point):
    return normal[0] * point[0] + normal[1] * point[1] + normal[2] * point[2]

def side(plane, point):
    return dot(plane, point) - plane[3] * point[3]

def normalize(point):
    divisor = reduce(gcd, point)
    if point[3] < 0:
        divisor = -divisor
    return tuple(value // divisor for value in point)

def area(p, q, r, i, j):
    """Sign of the oriented area after projection to coordinates i and j."""
    qi = q[i] * p[3] - p[i] * q[3]
    qj = q[j] * p[3] - p[j] * q[3]
    ri = r[i] * p[3] - p[i] * r[3]
    rj = r[j] * p[3] - p[j] * r[3]
    return qi * rj - qj * ri

def polygon(points, normal):
    """The exact boundary cycle of a planar convex hull; collinear extras are removed."""
    omitted = max(range(3), key=lambda k: abs(normal[k]))
    i, j = [k for k in range(3) if k != omitted]
    ordered = sorted(set(points), key=lambda p: (Fraction(p[i], p[3]), Fraction(p[j], p[3])))

    def chain(sequence):
        hull = []
        for point in sequence:
            while len(hull) >= 2 and area(hull[-2], hull[-1], point, i, j) <= 0:
                hull.pop()
            hull.append(point)
        return hull

    return chain(ordered)[:-1] + chain(reversed(ordered))[:-1]

def cube():
    vertices = [(*p, 1) for p in product((-S, S), repeat=3)]
    faces = {}
    for axis, sign in product(range(3), (-1, 1)):
        normal = tuple(sign if k == axis else 0 for k in range(3))
        row = (*normal, S)
        faces[row] = polygon([p for p in vertices if side(row, p) == 0], normal)
    return faces

def clip(faces, row):
    """Clip all boundary polygons and add the new cut face, in homogeneous coordinates."""
    row = tuple(row)
    values = {p: side(row, p) for face in faces.values() for p in face}
    if all(value <= 0 for value in values.values()):
        return faces
    if all(value >= 0 for value in values.values()):
        return {}  # The intersection has no three-dimensional interior.

    clipped = {}
    cut_points = set()
    for plane, face in faces.items():
        if all(values[p] <= 0 for p in face):
            clipped[plane] = face
            cut_points.update(p for p in face if values[p] == 0)
            continue
        remaining = []
        for p, q in zip(face, face[1:] + face[:1]):
            a, b = values[p], values[q]
            if a <= 0:
                remaining.append(p)
            if a * b < 0:
                remaining.append(normalize(tuple(a*y - b*x for x, y in zip(p, q))))
        cut_points.update(p for p in remaining if side(row, p) == 0)
        if len(remaining) >= 3:
            clipped[plane] = remaining
    cut_face = polygon(cut_points, row)
    if len(cut_face) >= 3:
        clipped[row] = cut_face
    return clipped

def body(rows):
    faces = cube()
    for row in rows:
        faces = clip(faces, row)
    return faces

def ceilroot(n):
    root = isqrt(n)
    return root if root * root == n else root + 1

def width_half(normal):
    return ceilroot(sum(value * value for value in normal) * (S // 2)**2)

def key(point):
    """Stable ordering key. It identifies vertices; all geometry still uses exact coordinates."""
    return tuple((2*x*G + point[3]*S) // (2*point[3]*S) for x in point[:3])

def surface(faces):
    faces = {plane: polygon(face, plane) for plane, face in faces.items()}
    vertices = sorted({p for face in faces.values() for p in face}, key=key)
    assert len(set(map(key, vertices))) == len(vertices)
    indices = {p: i for i, p in enumerate(vertices)}
    cycles = {row: [indices[p] for p in face] for row, face in faces.items()}
    edges = sorted({tuple(sorted((a, b))) for face in cycles.values()
                    for a, b in zip(face, face[1:] + face[:1])})
    return vertices, cycles, edges

def mixture(points, weights):
    assert min(weights) >= 0 and sum(weights) == G
    denominator = lcm(*(p[3] for p in points))
    xyz = tuple(sum(w*p[i]*(denominator // p[3]) for p, w in zip(points, weights))
                for i in range(3))
    return normalize((*xyz, denominator * G))

def check_leaf(faces, solution, parts=4):
    return check_surface(*surface(faces), solution, parts)

def check_surface(vertices, cycles, edges, solution, parts=4):
    colours = list(map(int, solution['o']))
    assert len(colours) == len(vertices) and set(colours) <= set(range(parts))

    apex_coordinates = solution.get('apex', [0, 0, 0])
    assert len(apex_coordinates) == 3 and all(isinstance(x, int) for x in apex_coordinates)
    apex = (*[x * (S // G) for x in apex_coordinates], 1)
    groups = [[apex] for _ in range(parts)]
    for point, colour in zip(vertices, colours):
        groups[colour].append(point)

    transitions = iter(solution['e'])
    for a, b in edges:
        if colours[a] == colours[b]:
            continue
        t = next(transitions)
        point = mixture((vertices[a], vertices[b]), (G-t, t))
        for colour in (colours[a], colours[b]):
            groups[colour].append(point)
    assert next(transitions, None) is None

    junctions = iter(solution['f'])
    for _, face in sorted(cycles.items()):
        changes = sum(colours[a] != colours[b] for a, b in zip(face, face[1:] + face[:1]))
        if changes <= 2:
            continue
        a, b, c, t, u = next(junctions)
        assert {a, b, c} <= set(face)
        point = mixture([vertices[a], vertices[b], vertices[c]], [t, u, G-t-u])
        for colour in {colours[a] for a in face}:
            groups[colour].append(point)
    assert next(junctions, None) is None

    def grid(point):
        return tuple(x * G // (S * point[3]) for x in point[:3])

    # Two physical points in the same grid cube contribute at most three.
    largest = 3
    for group in groups:
        for a, b in combinations(set(map(grid, group)), 2):
            distance_bound = sum((abs(x-y) + 1)**2 for x, y in zip(a, b))
            largest = max(largest, distance_bound)
    return largest
