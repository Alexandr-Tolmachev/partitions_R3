"""Replay the finite witnesses and verify the single-point deletions."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from finite_checker import distance, verify

ROOT = Path(__file__).resolve().parent

def beats_sphere(squared, diameter_squared):
    t = 6 * squared - 3 * diameter_squared
    return t > 0 and t * t > 3 * diameter_squared**2

def lower():
    for name, count, bound in [('gale66',66,'0.8881023969'),('gale90',90,'0.8894274493'),('lower145',145,'0.8905381449')]:
        path = ROOT/'witnesses'/(name+'.json')
        n, _, _ = verify(path)
        doc = json.loads(path.read_text())
        assert n == count and doc['lower_decimal'] == bound
        assert beats_sphere(doc['critical_squared'], doc['diameter_squared'])
    reference = json.loads((ROOT/'witnesses/voronov-table2.json').read_bytes())
    pts, colours = reference['points'], reference['colours']
    assert reference['coordinate_scale'] == 10**7
    assert len(set(map(tuple,pts))) == len(pts) == len(colours) == 101
    assert all(len(p)==3 and all(type(v) is int for v in p) for p in pts)
    assert set(colours)==set(range(4))
    pairs = [(distance(pts[i],pts[j]), colours[i]==colours[j]) for i,j in combinations(range(101),2)]
    within = max(d for d,equal in pairs if equal)
    whole = max(d for d,_ in pairs)
    assert (within,whole)==(79082101524278,100000021020030)
    assert Fraction(within,whole)<Fraction('0.889282')**2
    print('PASS 90-point optimum exceeds a four-colouring of the 101 points in Voronov, Table 2.')
    doc = json.loads((ROOT/'witnesses/gale66.json').read_text())
    pts = doc['points']
    ds = {(i,j):distance(pts[i],pts[j]) for i,j in combinations(range(len(pts)),2)}
    cols = json.loads((ROOT/'witnesses/gale66-deletions.json').read_text())
    assert len(cols)==len(pts)
    for vertex, colours in enumerate(cols):
        assert len(colours)==len(pts) and all(c in range(4) for c in colours)
        pairs = [(edge,z) for edge,z in ds.items() if vertex not in edge]
        diameter_squared = max(z for _,z in pairs)
        within = max(z for (i,j),z in pairs if colours[i]==colours[j])
        assert not beats_sphere(within,diameter_squared)
    print('PASS all 66 single deletions, each normalized by its own diameter.',flush=True)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    lower()
