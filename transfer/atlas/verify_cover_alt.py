#!/usr/bin/env python3
"""Independent second check of a verify_cover.py certificate (standard library only, exact).

Usage:  python3 verify_cover_alt.py CERT.json [CERT2.json ...]

It proves the same statement as verify_cover.py with different algorithms and shares no
code with it:

  T_out  the target with every sqrt(q) replaced by a 50-digit rational bound chosen so that
         each right side only grows (verify_cover.py uses 40 digits), so T is inside T_out.
  E_i    {n.x <= h + eps*||n||_1} over the planes n.x <= h through three points of cell i
         that have all its points on one side (all such planes, found by brute force over
         the triples, not only the facets); E_i is conv(cell i) with every facet pushed
         out by eps*||n||_1.
  (a) diam(E_i)^2 <= D^2, checked exactly on the vertices of E_i.
  (b) T_out is covered by E_1 u ... u E_k.  Instead of inclusion-exclusion of volumes,
      T_out is cut into convex pieces: a piece P inside some E_j is done; otherwise one
      cell E_j is chosen and P is split along its planes h_1, ..., h_m into
      P n {h_1 >= 0}, P n {h_1 <= 0, h_2 >= 0}, ..., and P n E_j.  The last part lies in
      E_j; the others meet E_j only on its boundary, so they are checked against the other
      cells.  Pieces with empty interior are dropped.  So when every branch ends inside a
      cell, T_out minus the union is a set of measure zero; it is open in T_out (the union is
      closed) and T_out is full-dimensional and convex, so it is empty.

Polytopes are vertex lists computed by clipping a cube; the set of planes tight at a new
vertex is found by evaluating every plane, and two vertices span an edge iff the normals of
the planes tight at both have rank 2.  Prints PASS or FAIL per certificate.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction

CUBE = 4


def isqrt_bounds(n, digits=50):
    """Rationals lo < sqrt(n) < hi with hi - lo = 10^-digits (n not a square)."""
    s = 10 ** digits
    r = math.isqrt(n * s * s)
    lo, hi = Fraction(r, s), Fraction(r + 1, s)
    if not (lo * lo < n < hi * hi):
        raise ArithmeticError(f"bad enclosure for sqrt({n})")
    return lo, hi


def int_plane(normal, rhs):
    """Primitive integer plane (a, b, c, d): a x + b y + c z <= d, from a rational row."""
    vals = [Fraction(x) for x in normal] + [Fraction(rhs)]
    m = 1
    for v in vals:
        m = m * v.denominator // math.gcd(m, v.denominator)
    ints = [int(v * m) for v in vals]
    g = 0
    for v in ints:
        g = math.gcd(g, v)
    if not any(ints[:3]):
        raise ValueError("zero normal")
    return tuple(v // g for v in ints)


def target_plane(r):
    a, b, c = int(r[0]), int(r[1]), int(r[2])
    terms = [(1, Fraction(r[3]))]
    if len(r) > 4:
        terms.append((2, Fraction(r[4])))
    if len(r) > 5:
        terms.append((3, Fraction(r[5])))
    if len(r) > 6:
        terms += [(int(q), Fraction(v)) for q, v in r[6].items()]
    rhs = Fraction(0)
    for q, v in terms:
        if v == 0:
            continue
        rq = math.isqrt(q)
        if rq * rq == q:
            rhs += v * rq
        else:
            lo, hi = isqrt_bounds(q)
            rhs += v * (hi if v > 0 else lo)
    return int_plane((a, b, c), rhs)


def plane_numerator(plane, point):
    """Signed plane evaluation times the point's positive denominator."""
    x, y, z, w = point
    a, b, c, d = plane
    return a*x + b*y + c*z - d*w


def cartesian(point):
    x, y, z, w = point
    return (Fraction(x, w), Fraction(y, w), Fraction(z, w))


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


class Poly:
    """Vertices of a full-dimensional polytope with, for each vertex, the planes tight at it."""

    def __init__(self, planes, verts):
        self.planes = planes          # list of plane tuples
        self.verts = verts            # ((X,Y,Z,W), tight planes), with W > 0

    @staticmethod
    def cube():
        planes = []
        for i in range(3):
            for s in (1, -1):
                n = [0, 0, 0]
                n[i] = s
                planes.append((n[0], n[1], n[2], CUBE))
        verts = []
        for p in itertools.product((CUBE, -CUBE), repeat=3):
            x = (*p, 1)
            verts.append((x, frozenset(pl for pl in planes if plane_numerator(pl, x) == 0)))
        return Poly(planes, verts)

    def cut(self, pl):
        """self n {pl <= 0}, or None if that has empty interior."""
        vals = [plane_numerator(pl, x) for x, _ in self.verts]
        if not any(v < 0 for v in vals):
            return None
        if all(v < 0 for v in vals):
            return self
        planes = self.planes + [pl]
        out = [(x, t | {pl} if v == 0 else t) for (x, t), v in zip(self.verts, vals) if v <= 0]
        neg = [(x, t, v) for (x, t), v in zip(self.verts, vals) if v < 0]
        pos = [(x, t, v) for (x, t), v in zip(self.verts, vals) if v > 0]
        for x, tx, vx in neg:
            for y, ty, vy in pos:
                common = list(tx & ty)
                if not any(cross(p[:3], q[:3]) != (0, 0, 0) for p, q in itertools.combinations(common, 2)):
                    continue                       # not an edge
                # In homogeneous coordinates, vy*x - vx*y lies on the plane.
                # vx < 0 < vy, so its fourth coordinate is positive.
                raw = tuple(vy * a - vx * b for a, b in zip(x, y))
                factor = math.gcd(*raw)
                z = tuple(component // factor for component in raw)
                out.append((z, frozenset(p for p in planes if plane_numerator(p, z) == 0)))
        return Poly(planes, out)

    def inside(self, planes):
        return all(plane_numerator(pl, x) <= 0 for pl in planes for x, _ in self.verts)

    def full_dim(self):
        pts = [cartesian(x) for x, _ in self.verts]
        if len(pts) < 4:
            return False
        p0 = pts[0]
        dif = [tuple(p[i] - p0[i] for i in range(3)) for p in pts[1:]]
        for a, b in itertools.combinations(dif, 2):
            n = cross(a, b)
            if n != (0, 0, 0) and any(n[0] * c[0] + n[1] * c[1] + n[2] * c[2] != 0 for c in dif):
                return True
        return False


def polytope(planes):
    P = Poly.cube()
    for pl in planes:
        P = P.cut(pl)
        if P is None:
            return None
    return P


def cell_planes(points, eps):
    """All planes through three of the points with every point on one side, pushed out by
    eps*||n||_1.  (Integer arithmetic on the points times a common denominator L.)"""
    L = 1
    for p in points:
        for c in p:
            L = L * c.denominator // math.gcd(L, c.denominator)
    P = sorted({tuple(int(c * L) for c in p) for p in points})
    planes = set()
    for p, q, r in itertools.combinations(P, 3):
        n = cross((q[0] - p[0], q[1] - p[1], q[2] - p[2]), (r[0] - p[0], r[1] - p[1], r[2] - p[2]))
        if n == (0, 0, 0):
            continue
        d = n[0] * p[0] + n[1] * p[1] + n[2] * p[2]
        hi = lo = False
        for s in P:
            v = n[0] * s[0] + n[1] * s[1] + n[2] * s[2] - d
            if v > 0:
                hi = True
            elif v < 0:
                lo = True
            if hi and lo:
                break
        for sg, bad in ((1, hi), (-1, lo)):
            if not bad:                    # all points on the side sg*(n.x - d) <= 0
                m = (sg * n[0], sg * n[1], sg * n[2])
                planes.add(int_plane(m, Fraction(sg * d, L) + eps * (abs(m[0]) + abs(m[1]) + abs(m[2]))))
    return sorted(planes)


def covered(P, avail, cells, stats):
    stats["pieces"] += 1
    for j in avail:
        if P.inside(cells[j]):
            return True
    if not avail:
        return False
    j = max(avail, key=lambda i: (sum(all(plane_numerator(pl, x) <= 0 for pl in cells[i]) for x, _ in P.verts), -i))
    rest = [i for i in avail if i != j]
    Q = P
    for pl in cells[j]:
        neg = (-pl[0], -pl[1], -pl[2], -pl[3])
        out = Q.cut(neg)                           # Q n {pl >= 0}
        if out is not None and not covered(out, rest, cells, stats):
            return False
        Q = Q.cut(pl)
        if Q is None:
            return True
    return True                                    # Q lies in E_j


def check(cert):
    T = polytope([target_plane(r) for r in cert["target"]["halfspaces"]])
    if T is None or not T.full_dim():
        raise ValueError("target has empty interior")
    if any(abs(c) == CUBE * x[3] for x, _ in T.verts for c in x[:3]):
        raise ValueError("target not inside the working cube")
    eps = Fraction(cert.get("padding", "0"))
    pts = [tuple(Fraction(c) for c in p) for p in cert["points"]]
    D = Fraction(cert["claimed_diameter"])
    cells, d2s = [], []
    for g in cert["cells"]:
        planes = cell_planes([pts[j] for j in g], eps)
        E = polytope(planes)
        if E is None or not E.full_dim() or any(abs(c) == CUBE * x[3] for x, _ in E.verts for c in x[:3]):
            raise ValueError("degenerate or unbounded cell")
        vertices = [cartesian(point) for point, _ in E.verts]
        d2s.append(max(sum((x[i] - y[i]) ** 2 for i in range(3))
                       for x, y in itertools.combinations(vertices, 2)))
        cells.append(planes)
    stats = {"pieces": 0}
    cov = covered(T, list(range(len(cells))), cells, stats)
    return {"covered": cov, "diam_ok": max(d2s) <= D * D, "pieces": stats["pieces"],
            "diam2": max(d2s), "PASS": cov and max(d2s) <= D * D}


def main(files):
    ok = True
    for f in files:
        r = check(json.load(open(f)))
        ok &= r["PASS"]
        print(f"{'PASS' if r['PASS'] else 'FAIL'}  {f}: covered {r['covered']} ({r['pieces']} pieces), "
              f"diam^2 <= D^2: {r['diam_ok']} (diam <= {math.sqrt(r['diam2']):.12f})", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
