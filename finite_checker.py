"""Verify the exact optimum for one finite configuration. Standard library only."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import json

def distance(a,b):
    return sum((v-w)**2 for v,w in zip(a,b))

def verify(path):
    d=json.loads(Path(path).read_text());points=d['points'];n=len(points)
    k=d.get('parts',4);assert type(k) is int and k>=1
    assert all(len(p)==3 and all(type(x) is int for x in p) for p in points)
    assert len(set(map(tuple,points)))==n
    ds={(i,j):distance(points[i],points[j]) for i,j in combinations(range(n),2)}
    D=max(ds.values());L=d['critical_squared'];assert D==d['diameter_squared'] and 0<L<D
    q=Fraction(d['lower_decimal']);assert q*q*D<L
    neighbours=[set() for _ in points]
    for (i,j),z in ds.items():
        if z>=L:neighbours[i].add(j);neighbours[j].add(i)
    colours=d['colouring_above'];assert len(colours)==n and set(colours)==set(range(k))
    assert max(z for (i,j),z in ds.items() if colours[i]==colours[j])==L
    clique=d['clique'];assert len(set(clique))==len(clique) and 1<=len(clique)<=k
    assert all(j in neighbours[i] for i,j in combinations(clique,2))
    assert all(type(v) is int and 0<=v<n for v in clique)
    start={v:c for c,v in enumerate(clique)}
    def replay(node,fixed):
        forced,split,children=node
        def available(v):
            assert 0<=v<n and v not in fixed
            return set(range(k))-{fixed[w] for w in neighbours[v] if w in fixed}
        for v in forced:
            allowed=available(v);assert len(allowed)==1
            fixed[v]=allowed.pop()
        allowed=sorted(available(split));assert len(allowed)==len(children)
        return 1+sum(replay(ch,{**fixed,split:c}) for ch,c in zip(children,allowed))
    nodes=replay(d['refutation'],start)
    edges=sum(map(len,neighbours))//2
    print(f'PASS {n} points, {edges} edges, {nodes} proof nodes, exact squared ratio {L}/{D}, strict lower bound {q}')
    return n,edges,nodes
