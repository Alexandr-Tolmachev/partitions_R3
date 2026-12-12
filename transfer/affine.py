"""Verify a diameter bound from integer affine scores on one or eight universal enclosures."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
import argparse
import json

DEN=1_000_000

def enclosure(case):
    rows=[]
    for i,j in combinations(range(3),2):
        for s,t in product((-1,1),repeat=2):
            a=[0,0,0];a[i]=DEN*s;a[j]=DEN*t
            rows.append((*a,707107))
    for i in range(3):
        a=[0,0,0];a[i]=2
        rows.append((*a,1))
    if case:
        sign=1 if case<=4 else -1
        negatives=(case-1)%4
        normals=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
        for i,u in enumerate(normals):
            s=sign if i==0 else (-1 if i>3-negatives else 1)
            rows.append((*[s*DEN*v for v in u],866026))
    return rows

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def dot(a,b):
    return sum(a[i]*b[i] for i in range(3))

def cell_vertices(rows):
    points=set()
    for a,b,c in combinations(rows,3):
        ab=cross(a,b);w=dot(ab,c)
        if not w: continue
        bc=cross(b,c);ca=cross(c,a)
        xyz=[a[3]*bc[i]+b[3]*ca[i]+c[3]*ab[i] for i in range(3)]
        if w<0: xyz=[-t for t in xyz];w=-w
        if all(dot(r,xyz)<=r[3]*w for r in rows):
            g=gcd(*xyz,w);points.add(tuple(v//g for v in [*xyz,w]))
    return points

def squared(a,b):
    return Fraction(sum((a[i]*b[3]-b[i]*a[3])**2 for i in range(3)),(a[3]*b[3])**2)

def score(rows,functions):
    assert all(len(f)==4 and all(type(x) is int for x in f) for f in functions)
    out=[]
    for i,f in enumerate(functions):
        cuts=[(*(g[j]-f[j] for j in range(3)),f[3]-g[3]) for j0,g in enumerate(functions) if j0!=i]
        vertices=cell_vertices(rows+cuts)
        out.append(max((squared(a,b) for a,b in combinations(vertices,2)),default=Fraction(0)))
    return out

def verify(data):
    assert 2*707107**2>=DEN**2 and 4*866026**2>=3*DEN**2
    k=data['parts'];cases=data['enclosures']
    assert type(k) is int and k>0
    assert [q['case'] for q in cases] in ([0],list(range(1,9)))
    values=[]
    for item in cases:
        f=item['scores']
        assert len(f)==k
        rows=enclosure(item['case'])
        values+=score(rows,f)
    b=max(values)
    assert b==Fraction(data['squared'])
    assert Fraction(data['upper'])>=0 and b<=Fraction(data['upper'])**2
    print(f"PASS k={k:2}, {len(cases)} enclosure(s), diameter <= {data['upper']}")
    return b

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',nargs='*',type=Path)
    args=p.parse_args()
    for f in args.file or sorted((Path(__file__).parent/'scores').glob('*.json')):
        verify(json.loads(f.read_bytes()))
