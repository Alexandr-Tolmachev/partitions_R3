#!/usr/bin/env python3
"""Independent second check of a covering tree (standard library only, exact).

Usage:  python3 verify_tree_alt.py TREE.json [--jobs N] [--skip-leaves]

Written separately from verify_tree.py and sharing no code with it or with verify_cover.py;
the leaf certificates are checked by verify_cover_alt.py.  The logic is the one described in
verify_tree.py and docs; the implementation differs where it can:

  * a body is a map  primitive integer normal a -> right side h(a)  (the least one seen), with
    h in Q(sqrt 2, sqrt 3, ...) stored as {squarefree q: rational};
  * comparisons of such numbers: equal iff all coefficients agree (square roots of distinct
    squarefree integers are linearly independent over Q); otherwise the sign is read from
    rational enclosures of the square roots at 60, 120, ... digits;
  * a leaf certificate need not repeat the node's rows exactly: every row of the certificate
    must be implied by a row of the node with the same normal (so the node's body lies in the
    certificate's target), which is all the argument needs;
  * a symmetric reference needs a signed permutation g with every row (and contact row) of the
    target implied by a row of g(node).

Checks: the root is the rhombic dodecahedron R; split, contact and cwcut nodes are recomputed;
every reference resolves; the graph of tree edges and reference edges has no cycle; every leaf
certificate passes verify_cover_alt.check.  Prints the bound max claimed_diameter.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_cover_alt  # noqa: E402  (independent leaf checker)

# ------------------------------------------------------------- numbers a + sum b_q sqrt(q)


def squarefree(n):
    """n = k^2 s, s squarefree: (k, s)."""
    k, s, p = 1, n, 2
    while p * p <= s:
        while s % (p * p) == 0:
            s //= p * p
            k *= p
        p += 1
    return k, s


def num(d):
    """Canonical number from {q: rational}: square factors pulled out, zero terms dropped."""
    out = {}
    for q, v in d.items():
        q = int(q)
        if q <= 0:
            raise ValueError("bad radicand")
        k, s = squarefree(q)
        out[s] = out.get(s, Fraction(0)) + k * Fraction(v)
    return {q: v for q, v in out.items() if v != 0}


def add(*xs):
    out = {}
    for x in xs:
        for q, v in x.items():
            out[q] = out.get(q, Fraction(0)) + v
    return {q: v for q, v in out.items() if v != 0}


def scale(x, c):
    return {q: v * c for q, v in x.items() if v * c != 0}


def sign(x):
    if not x:
        return 0
    for digits in (60, 120, 240, 480):
        lo = hi = Fraction(0)
        s = 10 ** digits
        for q, v in x.items():
            if q == 1:
                lo += v
                hi += v
                continue
            r = math.isqrt(q * s * s)
            a, b = Fraction(r, s), Fraction(r + 1, s)
            lo += min(v * a, v * b)
            hi += max(v * a, v * b)
        if lo > 0:
            return 1
        if hi < 0:
            return -1
    raise ArithmeticError("sign undecided")


def le(x, y):
    return sign(add(x, scale(y, -1))) <= 0


def norm(u):
    """|u| as a number."""
    k, s = squarefree(sum(c * c for c in u))
    return {s: Fraction(k)}


def inv_norm(u):
    """1/|u| = sqrt(s)/(k s)."""
    k, s = squarefree(sum(c * c for c in u))
    return {s: Fraction(1, k * s)}


def field(c):
    """A split threshold: [c0, c1, c2, {q: c_q}] meaning c0 + c1 sqrt2 + c2 sqrt3 + ..."""
    d = {1: Fraction(c[0])}
    if len(c) > 1:
        d[2] = d.get(2, 0) + Fraction(c[1])
    if len(c) > 2:
        d[3] = d.get(3, 0) + Fraction(c[2])
    if len(c) > 3:
        for q, v in c[3].items():
            d[int(q)] = d.get(int(q), 0) + Fraction(v)
    return num(d)

# ------------------------------------------------------------- bodies


def prim(a, h):
    """(primitive normal, right side) for a.x <= h with an integer normal a."""
    g = math.gcd(*a)
    if g == 0:
        raise ValueError("zero normal")
    return tuple(c // g for c in a), scale(h, Fraction(1, g))


def put(H, a, h):
    """H with the row a.x <= h added (kept only if tighter)."""
    a, h = prim(a, h)
    H = dict(H)
    if a not in H or le(h, H[a]):
        H[a] = h
    return H


def implied(big, small):
    """Every row of `small` is implied by the row of `big` with the same normal."""
    return all(a in big and le(big[a], h) for a, h in small.items())


def cert_body(rows):
    H = {}
    for r in rows:
        d = {1: Fraction(r[3])}
        if len(r) > 4:
            d[2] = d.get(2, 0) + Fraction(r[4])
        if len(r) > 5:
            d[3] = d.get(3, 0) + Fraction(r[5])
        if len(r) > 6:
            for q, v in r[6].items():
                d[int(q)] = d.get(int(q), 0) + Fraction(v)
        H = put(H, [int(r[0]), int(r[1]), int(r[2])], num(d))
    return H


def key(u):
    u = tuple(int(c) for c in u)
    return u if next(c for c in u if c) > 0 else tuple(-c for c in u)


def dot(u, v):
    return sum(int(a) * int(b) for a, b in zip(u, v))


GROUP = []
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        GROUP.append(tuple(tuple(sg[i] if perm[i] == j else 0 for j in range(3)) for i in range(3)))


def mat(g, v):
    return tuple(sum(g[i][j] * v[j] for j in range(3)) for i in range(3))


def image(g, H):
    return {mat(g, a): h for a, h in H.items()}


def image_c(g, C):
    return {(key(mat(g, k)), mat(g, a)): h for (k, a), h in C.items()}


def implied_c(big, small):
    return all(ka in big and le(big[ka], h) for ka, h in small.items())


def put_c(C, u, a, h):
    a, h = prim(a, h)
    C = dict(C)
    k = (key(u), a)
    if k not in C or le(h, C[k]):
        C[k] = h
    return C

# ------------------------------------------------------------- the tree


def cut_row(H, C, cut):
    t = tuple(int(c) for c in cut["t"])
    u = tuple(int(c) for c in cut["u"])
    side = int(cut["side"])
    if side not in (0, 1) or not any(u):
        raise ValueError("bad cut")
    iu = inv_norm(u)
    acc, rhs = [0, 0, 0], {}
    for normal, shifted, lam in cut["lam"]:
        a, lam, shifted = tuple(int(c) for c in normal), Fraction(lam), int(shifted)
        if lam < 0:
            raise ValueError("negative multiplier")
        if shifted in (0, 1):
            if a not in H:
                raise ValueError(f"no row with normal {a}")
            h = H[a]
            if shifted == 1:                       # row of body - w:  a.p <= h - a.w
                h = add(h, scale(iu, -dot(a, u)))
        elif shifted == 2:
            if (key(u), a) not in C:
                raise ValueError(f"no contact row {a} for direction {u}")
            h = C[(key(u), a)]
        else:
            raise ValueError("bad shifted flag")
        acc = [acc[i] + lam * a[i] for i in range(3)]
        rhs = add(rhs, scale(h, lam))
    if tuple(acc) != t:
        raise ValueError("multipliers do not give t")
    rhs = add(rhs, norm(t))                        # |x - p| <= 1  (and |x - p - w| <= 1)
    if side:
        rhs = add(rhs, scale(iu, dot(t, u)))
    return t, rhs


class Walker:
    def __init__(self, base):
        self.base = base
        self.ids, self.refs, self.leaves, self.edges = {}, [], [], {}
        self.count = {"split": 0, "contact": 0, "cwcut": 0, "cuts": 0, "leaf": 0, "symmetric": 0}

    def walk(self, node, H, C, path):
        kind = node["type"]
        self.count[kind] = self.count.get(kind, 0) + 1
        if "id" in node:
            if node["id"] in self.ids:
                raise ValueError(f"duplicate id {node['id']}")
            self.ids[node["id"]] = (H, C, path)
        self.edges[path] = []
        if kind == "split":
            u = [int(c) for c in node["u"]]
            c = field(node["c"])
            ch = node["children"]
            if len(ch) != 2 or not any(u):
                raise ValueError(f"{path}: bad split")
            self.edges[path] = [path + "0", path + "1"]
            self.walk(ch[0], put(H, [-x for x in u], scale(c, -1)), C, path + "0")          # u.x >= c
            self.walk(ch[1], put(H, u, add(c, norm(u))), C, path + "1")                     # u.x <= c + |u|
        elif kind == "contact":
            u, v = [int(x) for x in node["u"]], [int(x) for x in node["v"]]
            c = field(node["c"])
            ch = node["children"]
            if len(ch) != 2 or dot(u, v) != 0 or not any(u) or not any(v):
                raise ValueError(f"{path}: bad contact split")
            self.edges[path] = [path + "0", path + "1"]
            self.walk(ch[0], H, put_c(C, u, [-x for x in v], scale(c, -1)), path + "0")      # v.p >= c
            self.walk(ch[1], H, put_c(C, u, v, c), path + "1")                              # v.p <= c
        elif kind == "cwcut":
            rows = [cut_row(H, C, cut) for cut in node["cuts"]]
            self.count["cuts"] += len(rows)
            H2 = H
            for t, h in rows:
                H2 = put(H2, list(t), h)
            self.edges[path] = [path + "c"]
            self.walk(node["child"], H2, C, path + "c")
        elif kind == "leaf":
            self.leaves.append((node["id"], H, node["cert"], path))
        elif kind == "symmetric":
            if "id" in node:
                raise ValueError(f"{path}: a reference cannot be a target")
            self.refs.append((H, C, node["to"], path))
        else:
            raise ValueError(f"{path}: unknown node type {kind}")


def root_body():
    H = {}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for si, sj in itertools.product((1, -1), repeat=2):
            a = [0, 0, 0]
            a[i], a[j] = si, sj
            H = put(H, a, {2: Fraction(1, 2)})                 # |x_i| + |x_j| <= 1/sqrt 2
    return H


def _leaf(job):
    base, cert = job
    try:
        with open(os.path.join(base, cert)) as stream:
            return verify_cover_alt.check(json.load(stream))
    except Exception as exc:
        raise RuntimeError(f"Failed to verify {cert}") from exc


def main(argv):
    jobs, skip, files = 1, False, []
    progress_every = 1
    i = 0
    while i < len(argv):
        if argv[i] == "--jobs":
            jobs = int(argv[i + 1])
            i += 2
        elif argv[i] == "--progress-every":
            progress_every = int(argv[i + 1])
            if progress_every < 1:
                raise ValueError("--progress-every must be positive")
            i += 2
        elif argv[i] == "--skip-leaves":
            skip, i = True, i + 1
        else:
            files.append(argv[i])
            i += 1
    tree = json.load(open(files[0]))
    base = os.path.dirname(os.path.abspath(files[0]))
    W = Walker(base)
    W.walk(tree["root"], root_body(), {}, "r")
    for H, C, to, path in W.refs:
        if to not in W.ids:
            raise ValueError(f"{path}: reference to unknown node {to}")
        Ht, Ct, tpath = W.ids[to]
        if not any(implied(image(g, H), Ht) and implied_c(image_c(g, C), Ct) for g in GROUP):
            raise ValueError(f"{path}: no symmetry maps it into node {to}")
        W.edges[path] = [tpath]
    color = {}
    for s in W.edges:                                    # iterative DFS: no cycle
        if s in color:
            continue
        stack = [(s, iter(W.edges[s]))]
        color[s] = 1
        while stack:
            v, it_ = stack[-1]
            w = next(it_, None)
            if w is None:
                color[v] = 2
                stack.pop()
            elif color.get(w) == 1:
                raise ValueError(f"cycle through {w}")
            elif w not in color:
                color[w] = 1
                stack.append((w, iter(W.edges[w])))
    worst, todo = Fraction(0), []
    for lid, H, cert_file, path in W.leaves:
        cert = json.load(open(os.path.join(base, cert_file)))
        if int(cert["parts"]) != int(tree["parts"]) or len(cert["cells"]) != int(tree["parts"]):
            raise ValueError(f"leaf {lid}: wrong number of parts")
        if not implied(H, cert_body(cert["target"]["halfspaces"])):
            raise ValueError(f"leaf {lid}: the node's body is not inside the certificate's target")
        worst = max(worst, Fraction(cert["claimed_diameter"]))
        todo.append((lid, cert_file))
    c = W.count
    print(f"tree OK: {c['split']} splits, {c['contact']} contact splits, {c['cuts']} cuts in {c['cwcut']} cwcut nodes, "
          f"{c['leaf']} leaves, {c['symmetric']} references, no cycle", flush=True)
    ok = True
    if not skip:
        if jobs > 1:
            import multiprocessing
            res = multiprocessing.Pool(jobs).imap(_leaf, [(base, f) for _, f in todo])
        else:
            res = map(_leaf, [(base, f) for _, f in todo])
        for number, ((lid, f), r) in enumerate(zip(todo, res), 1):
            ok &= r["PASS"]
            if not r["PASS"] or number % progress_every == 0 or number == len(todo):
                print(f"  {'PASS' if r['PASS'] else 'FAIL'} {number}/{len(todo)}: {lid}, "
                      f"{r['pieces']} pieces, diam <= {math.sqrt(r['diam2']):.12f}", flush=True)
    print(("ALL PASS" if ok else "FAILURE") + f" (independent check): {tree['parts']} parts of diameter <= "
          f"{float(worst):.10f} (exact {worst})" + (" [leaves not checked]" if skip else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
