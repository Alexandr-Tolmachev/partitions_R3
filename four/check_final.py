"""One pass over the final four-part proof. No earlier bounds or score caches are inputs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import partial
from itertools import combinations
import gzip
import json
from pathlib import Path
import subprocess
import sys
import os

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'engine'))
import exact as E
import surface
import lens
import witness
import verify_cover_alt as cover
import verify_tree_alt as tree
from pairs import bad, cap_bound, groups, squared_grid_bound

def unpack(path):
    with gzip.open(path,'rt') as stream:
        return json.load(stream)

def bounds(rows):
    out={}
    for *normal,h in rows:
        n=tuple(normal)
        out[n]=min(out.get(n,h),h)
    return out

def enclosure(rows,outer):
    given=bounds(rows)
    pending=[r for r in outer if tuple(r[:3]) not in given or given[tuple(r[:3])]>r[3]]
    if pending:
        verts={v for f in E.body(rows).values() for v in f}
        assert len(verts)>=4
        assert all(E.side(r,v)<=0 for r in pending for v in verts)

def allowed_rows(rows,H):
    assert all(tuple(r[:3]) in H and H[tuple(r[:3])]<=r[3] for r in rows)

def impossible(history,case):
    (a,b),r=case
    return any(sum((v-w)**2 for v,w in zip(c,d))>(E.G+r+s)**2
               for (u,v),s in history for c in (a,b) for d in (u,v))

def pair_branch(proof,bags,H,parts,history=(),*,direct_trials=False):
    if direct_trials:
        # Keep the trial cells. Two vertices with identical grid floors can
        # differ by less than one grid step in each of the three coordinates.
        return max((squared_grid_bound(a, b) for bag in bags
                    for a, b in combinations(bag, 2)), default=3)
    goal=proof.get('pair_goal',proof.get('source_pair_goal'))
    assert type(goal) is int and goal>0
    used=set()
    for candidate in bad(bags,goal):
        if impossible(history,candidate):
            continue
        (a,b),r=candidate
        for i,opt in enumerate(proof['branches']):
            next_node=opt['leaf']
            if 'pair_goal' in next_node and opt.get('for_pair')!=[list(a),list(b)]:
                continue
            cuts=opt['cuts']
            if all(any(cap_bound(point,r,row[:3])<=row[3] for point in (a,b)) for row in cuts):
                if i not in used or 'pair_goal' in next_node:
                    new=dict(H)
                    for n,t in bounds(cuts).items(): new[n]=min(new.get(n,t),t)
                    assert recurse(next_node,new,parts,(*history,candidate))<=goal**2
                    used.add(i)
                break
        else:
            raise ValueError('Uncovered long pair')
    return goal**2

def recurse(node,H,parts,history=(),*,direct_trials=False):
    if 'restrict' in node:
        rows=node['restrict']
        allowed_rows(rows,H)
        outer=node.get('outer',rows)
        if 'outer' in node: enclosure(rows,outer)
        return recurse(node['proof'],bounds(outer),parts,history,direct_trials=direct_trials)
    if 'pair_goal' in node:
        test=node['test']
        surface.check(test,H,parts)
        return pair_branch(node,groups(test,parts),H,parts,history,direct_trials=direct_trials)
    if 'normal' in node:
        children=node['children']
        assert len(children)==2
        return max(recurse(n,h,parts,history,direct_trials=direct_trials) for n,h in zip(children,witness.branches(node,H)))
    if 'chords' in node:
        return recurse(node['child'],lens.apply(node,H),parts,history,direct_trials=direct_trials)
    if 'u' in node:
        u=node['u'];c=node['c'];children=node['children']
        assert len(children)==2 and len(u)==3 and any(u)
        vals=[]
        for sign,n in zip((1,-1),children):
            a=tuple(sign*v for v in u);b=sign*c+E.width_half(u)
            h=dict(H);h[a]=min(h.get(a,b),b)
            vals.append(recurse(n,h,parts,history,direct_trials=direct_trials))
        return max(vals)
    return surface.check(node,H,parts)[0]

def check_case(job, *, direct_trials=False):
    key,parts=job
    item=unpack(HERE/'cases'/(key+'.json.gz'))
    H=surface.source_rows(item['cover'] if 'cover' in item else item)
    if 'cover' not in item:
        return Fraction(recurse(item['proof'],H,parts,direct_trials=direct_trials),E.G**2)
    src=item['cover']
    assert src['parts']==len(src['cells'])==parts
    assert cover.check(src)['PASS']
    if 'source_refine' not in item:
        return Fraction(src['claimed_diameter'])**2
    proof=item['source_refine']
    if 'source_pair_goal' not in proof:
        return Fraction(recurse(proof,H,parts,direct_trials=direct_trials),E.G**2)
    bags=[]
    points=[tuple(map(Fraction,p)) for p in src['points']]
    for group in src['cells']:
        hull=cover.polytope(cover.cell_planes([points[i] for i in group],Fraction(src['padding'])))
        assert hull is not None and hull.full_dim()
        bags.append(sorted({tuple(v*E.G//1 for v in p) for p,_ in hull.verts}))
    return Fraction(pair_branch(proof,bags,H,parts,direct_trials=direct_trials),E.G**2)

def root_cases():
    data=unpack(HERE/'root.json.gz')
    w=tree.Walker(str(HERE));w.walk(data['root'],tree.root_body(),{},'r')
    for H,C,to,path in w.refs:
        Ht,Ct,tpath=w.ids[to]
        assert any(tree.implied(tree.image(g,H),Ht) and tree.implied_c(tree.image_c(g,C),Ct) for g in tree.GROUP)
        w.edges[path]=[tpath]
    seen=set();active=set()
    def visit(path):
        assert path not in active
        if path in seen:return
        active.add(path)
        for child in w.edges[path]:visit(child)
        active.remove(path);seen.add(path)
    visit('r')
    keys=[]
    for lid,H,file,path in w.leaves:
        key=Path(file).stem
        assert path in seen and key not in keys
        item=unpack(HERE/'cases'/(key+'.json.gz'))
        assert tree.implied(H,tree.cert_body((item['cover'] if 'cover' in item else item)['target']['halfspaces']))
        keys.append(key)
    assert len(keys)==450 and data['parts']==4
    return [(key,data['parts']) for key in keys]

def setup(engine):
    if engine!='python':
        import check_native
        check_native.setup(engine)

if __name__=='__main__':
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise SystemExit('Enable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--engine',choices=['clip','triples','python'],default='clip')
    p.add_argument('--direct-trials', action='store_true',
                   help='Measure the four trial cells directly at each long-pair test.')
    args=p.parse_args()
    if args.jobs<1:p.error('Use a positive number of workers.')
    jobs=root_cases()
    if args.engine!='python':
        cmd=[os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared','-ftrapv']
        if args.engine=='clip':cmd.append('-DINCIDENCE_CLIP')
        subprocess.run(cmd+[str(HERE/'engine/leafscore.cpp'),'-o',str(HERE/'engine'/('leaf'+args.engine+'.so'))],check=True)
    with ProcessPoolExecutor(args.jobs,initializer=setup,initargs=(args.engine,)) as pool:
        worst=0
        score_case = partial(check_case, direct_trials=args.direct_trials)
        for i,v in enumerate(pool.map(score_case,jobs,chunksize=1),1):
            worst=max(v,worst)
            if i%100==0:print('Checked',i,'classes',flush=True)
    if args.direct_trials:
        assert worst == Fraction(4378649764636593, 5000000000000000), worst
        assert Fraction('0.9358')**2 < worst < Fraction('0.93581')**2
        print('PASS direct trial cells. Upward-rounded diameter bound 0.93581.', flush=True)
    else:
        assert worst == Fraction(1747701425327821, 2000000000000000), worst
        assert worst < Fraction('0.9348')**2
    print('PASS 450 classes. Exact squared diameter bound',worst,flush=True)
