"""Verify the eleven common enclosures once and use them with any set of cell scores."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import affine
import verify_cover_alt as cv
import verify_tree_alt as tree

def octant_case(i):
    H=tree.root_body()
    for j in range(3):
        H=tree.put(H,[int(j==h) for h in range(3)],{1:Fraction(1,2)})
    for j,u in enumerate(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))):
        s=(1 if i<=4 else -1) if j==0 else (-1 if j>3-(i-1)%4 else 1)
        H=tree.put(H,[s*v for v in u],{3:Fraction(1,2)})
    return H

def check_enclosures():
    base=json.loads((HERE/'branches.json').read_bytes())
    assert set(base)=={f'o{i}' for i in range(1,9)}
    leaves={}
    for i in range(1,9):
        w=tree.Walker(str(HERE));w.walk(base[f'o{i}'],octant_case(i),{},'r')
        for H,C,to,p in w.refs:
            assert to in w.ids
            Ht,Ct,path=w.ids[to]
            assert any(tree.implied(tree.image(g,H),Ht) and tree.implied_c(tree.image_c(g,C),Ct) for g in tree.GROUP)
            w.edges[p]=[path]
        seen=set();active=set()
        def visit(p):
            assert p not in active
            if p in seen:return
            active.add(p)
            for c in w.edges[p]:visit(c)
            active.remove(p);seen.add(p)
        visit('r')
        for _,H,cert,p in w.leaves:
            file=HERE/'body'/cert
            assert p in seen and file.name==cert and cert not in leaves
            data=json.loads(file.read_bytes())
            assert tree.implied(H,tree.cert_body(data['target']['halfspaces']))
            leaves[cert]=file
    assert len(leaves)==11
    return leaves

def bound_rows(data):
    # target_plane returns an outward rational plane (integer homogeneous row).
    # Round its support again after restoring the original normal for small integers.
    result=[]
    for row in data['target']['halfspaces']:
        a,b,c,h=cv.target_plane(row)
        j=next(j for j in range(3) if row[j])
        assert all((a,b,c)[z]*row[j]==row[z]*(a,b,c)[j] for z in range(3))
        v=Fraction(h*row[j],(a,b,c)[j])
        H=-((-v.numerator*affine.DEN)//v.denominator)
        result.append(tuple(affine.DEN*x for x in row[:3])+(H,))
    return result

def one(args):
    p,f,k=args;doc=json.loads(p.read_bytes())
    if f is None:
        assert len(doc['cells'])==doc['parts']==k and cv.check(doc)['PASS']
        return Fraction(doc['claimed_diameter'])**2
    assert len(f)==k
    return max(affine.score(bound_rows(doc),f))

def main():
    if not __debug__: raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parts',nargs='*',type=int)
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--certificate',type=Path,help='Verify a user-supplied affine-score file.')
    a=parser.parse_args()
    if a.jobs<1:parser.error('Use a positive number of workers.')
    leaves=check_enclosures()
    print('PASS 8 sign classes, 11 common enclosures.',flush=True)
    custom=json.loads(a.certificate.read_bytes()) if a.certificate else None
    if custom is not None and a.parts:parser.error('Choose part counts or a supplied certificate.')
    for k in ([custom['parts']] if custom is not None else (a.parts or [4,9,11,12])):
        assert type(k) is int and k>0
        if k==9 and custom is None:
            jobs=[(p,None,9) for p in leaves.values()]
            expected=Fraction('0.7308003310')**2;upper='0.7308003310'
        else:
            rec=custom if custom is not None else json.loads((HERE/'scores'/f'k{k}.json').read_bytes())
            assert rec['parts']==k and set(rec['scores'])==set(leaves)
            jobs=[(p,rec['scores'][name],k) for name,p in leaves.items()]
            expected=Fraction(rec['squared']);upper=rec['upper']
        with ProcessPoolExecutor(a.jobs) as pool:w=max(pool.map(one,jobs))
        assert w==expected and Fraction(upper)>=0 and w<=Fraction(upper)**2
        print(f'PASS k={k}: diameter <= {upper}',flush=True)

if __name__=='__main__':main()
