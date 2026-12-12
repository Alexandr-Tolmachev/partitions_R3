"""Fit affine scores on the eleven fixed enclosures and certify the resulting bound."""
import argparse
import ctypes
from fractions import Fraction
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import warnings

import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'atlas'))
from check_atlas import affine, bound_rows, check_enclosures

def start_sites(planes,k,rng):
    # Every enclosure lies in [-1,1]^3. Draw interior points, then run Lloyd iterations.
    batches=[]
    while sum(map(len,batches)) < max(400,10*k):
        points=rng.uniform(-.72,.72,(2400,3))
        batches.append(points[(points@planes[:,:3].T <= planes[:,3]).all(axis=1)])
    points=np.vstack(batches)
    sites=points[rng.choice(len(points),k,replace=False)]
    for _ in range(12):
        labels=((points[:,None,:]-sites)**2).sum(axis=2).argmin(axis=1)
        sites=np.array([points[labels==i].mean(0) if np.any(labels==i) else sites[i] for i in range(k)])
    return np.c_[2*sites,-(sites**2).sum(1)]

def fit(planes,initial,score,steps):
    k=len(initial)
    scores=initial-initial[0]
    scores=scores/np.abs(scores).max()
    free=np.ones_like(scores,dtype=bool);free[0]=False
    free.flat[np.argmax(abs(scores))]=False
    cached=None;last=None;best=(float('inf'),scores.copy())
    def evaluate(z):
        nonlocal cached,last,best
        if last is None or not np.array_equal(last,z[:-1]):
            f=scores.copy();f[free]=z[:-1]
            values=np.empty(k);jacobian=np.empty((k,k,4))
            score(len(planes),k,planes.ctypes.data,f.ctypes.data,values.ctypes.data,jacobian.ctypes.data)
            if max(values)<best[0] and min(values)>0:best=(max(values),f.copy())
            cached=(values,jacobian[:,free]);last=z[:-1].copy()
        return cached
    z=np.r_[scores[free],1.]
    z[-1]=max(evaluate(z)[0]);grad=np.zeros_like(z);grad[-1]=1.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        minimize(lambda t:t[-1],z,jac=lambda t:grad,method='SLSQP',
                 constraints=[{'type':'ineq','fun':lambda t:t[-1]-evaluate(t)[0],
                               'jac':lambda t:np.c_[-evaluate(t)[1],np.ones(k)]}],
                 bounds=[(-3,3)]*(len(z)-1)+[(0,3)],options={'maxiter':steps,'ftol':1e-10})
    return np.rint(best[1]*100000).astype(int).tolist()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parts',type=int)
    parser.add_argument('output',type=Path)
    parser.add_argument('--starts',type=int,default=3)
    parser.add_argument('--steps',type=int,default=60)
    parser.add_argument('--seed',type=int,default=410)
    args=parser.parse_args()
    if not __debug__ or min(args.parts,args.starts,args.steps)<1 or args.output.exists():
        parser.error('Enable assertions, choose positive counts and a fresh output filename.')
    if args.parts==1:parser.error('The one-part bound equals one; choose k >= 2.')
    leaves=check_enclosures()
    rng=np.random.default_rng(args.seed);items={};worst=Fraction(0)
    with tempfile.TemporaryDirectory() as temp:
        library_path=Path(temp)/'score.so'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',
                        str(HERE/'score.cpp'),'-o',str(library_path)],check=True)
        library=ctypes.CDLL(str(library_path))
        P=ctypes.c_void_p
        library.score.argtypes=[ctypes.c_int,ctypes.c_int,P,P,P,P]
        for name,path in sorted(leaves.items()):
            rows=bound_rows(json.loads(path.read_bytes()))
            planes=np.array(rows,dtype=float);planes/=np.linalg.norm(planes[:,:3],axis=1)[:,None]
            best=None
            for _ in range(args.starts):
                candidate=fit(planes,start_sites(planes,args.parts,rng),library.score,args.steps)
                value=max(affine.score(rows,candidate))
                if best is None or value<best[0]: best=(value,candidate)
            worst=max(worst,best[0]);items[name]=best[1]
    scale=10**6
    n=isqrt(worst.numerator*scale**2//worst.denominator)
    n+=int(n*n*worst.denominator < worst.numerator*scale**2)
    upper=f'{n//scale}.{n%scale:06d}'
    artifact={'parts':args.parts,'upper':upper,'squared':str(worst),'scores':items}
    args.output.write_text(json.dumps(artifact,separators=(',',':'))+'\n')
    print(f'Certified for k={args.parts}: {upper}')
if __name__=='__main__':main()
