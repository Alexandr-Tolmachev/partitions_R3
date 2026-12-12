"""Localize a failed partition by the two vertices that witness its failure."""
from pathlib import Path
import sys
from itertools import combinations
from math import isqrt
import exact as E
def groups(node,parts):
    faces=E.body(node['rows'])
    if node.get('mesh'):
        from mesh import boundary
        points,cycles,edges=boundary(faces)
    else:
        points,cycles,edges=E.surface(faces)
    col=list(map(int,node['o']));assert len(points)==len(col)
    apex=(*[v*(E.S//E.G) for v in node.get('apex',[0,0,0])],1)
    bags=[[apex] for _ in range(parts)]
    for p,c in zip(points,col):bags[c].append(p)
    weights=iter(node['e'])
    for a,b in edges:
        if col[a]==col[b]:continue
        t=next(weights)
        p=E.mixture([points[a],points[b]],[E.G-t,t])
        bags[col[a]].append(p);bags[col[b]].append(p)
    assert next(weights,None) is None
    weights=iter(node['f'])
    for face in (v for _,v in sorted(cycles.items())):
        if sum(col[a]!=col[b] for a,b in zip(face,face[1:]+face[:1]))<=2:continue
        a,b,c,t,u=next(weights);assert {a,b,c}<=set(face)
        p=E.mixture([points[a],points[b],points[c]],[t,u,E.G-t-u])
        for i in {col[j] for j in face}:bags[i].append(p)
    assert next(weights,None) is None
    return [sorted({tuple(x//(2*p[3]) for x in p[:3]) for p in bag}) for bag in bags]
def squared_grid_bound(a, b):
    """Upper bound in squared grid units for points with the given coordinate floors."""
    return sum((abs(v - w) + 1)**2 for v, w in zip(a, b))

def bad(bags,goal):
    items={}
    for bag in bags:
        for a,b in combinations(bag,2):
            sq=squared_grid_bound(a,b)
            if sq>goal*goal:
                items[a,b]=E.ceilroot(sq-goal*goal)+2
    return sorted(items.items(),key=lambda z:(-z[1],z[0]))
def cap_bound(a,r,n):
    return 2*sum(x*y for x,y in zip(a,n))+E.ceilroot(4*(E.G+r)**2*sum(x*x for x in n))
