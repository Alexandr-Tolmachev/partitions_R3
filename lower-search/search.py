from pathlib import Path
import numpy as np,ctypes as C
from scipy.spatial.distance import pdist
from scipy.optimize import linprog,minimize
from scipy.sparse import coo_matrix
d=C.CDLL(str(Path(__file__).with_name('colour.so')));d.solve.argtypes=[C.c_int,C.c_int,C.c_void_p];d.solve.restype=C.c_longlong
def solve(n,e):
 pairs=np.ascontiguousarray(e,dtype=np.int32)
 return d.solve(n,len(e),pairs.ctypes.data)
def arrays(X):
 n=len(X);i,j=np.triu_indices(n,1);v=X[i]-X[j];ds=np.linalg.norm(v,axis=1)
 return np.column_stack((i,j)),v,ds
def ratio(X,edge):
 pairs,v,dist=arrays(X);return min(dist[edge])/max(dist)
def optimize(X,edge,steps=70):
 X=X.copy();n=len(X);pairs=arrays(X)[0];i,j=pairs.T
 trust=.002
 for it in range(steps):
  pairs,v,ds=arrays(X);X/=max(ds);v/=max(ds);ds/=max(ds);lo=min(ds[edge]);near=.055
  top=np.where(ds>1-near)[0];bot=np.where(edge&(ds<lo+near))[0]
  ids=np.r_[top,bot];rows=np.arange(len(ids));sign=np.r_[np.ones(len(top)),-np.ones(len(bot))]
  dirs=v[ids]/ds[ids,None]*sign[:,None]
  ix=np.r_[rows.repeat(3),rows.repeat(3),rows[len(top):]]
  col=np.r_[(3*i[ids,None]+np.arange(3)).ravel(),(3*j[ids,None]+np.arange(3)).ravel(),np.full(len(bot),3*n)]
  A=coo_matrix((np.r_[dirs.ravel(),-dirs.ravel(),np.ones(len(bot))],(ix,col)),shape=(len(ids),3*n+1)).tocsr()
  b=np.r_[1-ds[top],ds[bot]-lo]
  res=linprog(np.r_[np.zeros(3*n),-1],A_ub=A,b_ub=b,bounds=[(-trust,trust)]*(3*n)+[(0,.1)],method='highs',options={'threads':1,'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  if not res.success:break
  step=res.x[:-1].reshape(n,3)
  options=[(ratio(X+s*step,edge),s) for s in [1,.5,.25,.125,.0625,.025]]
  value,scale=max(options)
  if value<=lo+4e-12:trust*=.35
  else:X+=scale*step;trust=min(.015,trust*(1.3 if scale>=.5 else .65))
  if trust<1e-7:break
 return X

def extend(X,rng,m):
 # Support points of intersection of all unit balls. Subsequent points
 # see previous additions as well, keeping the diameter bounded.
 for _ in range(m):
  k=rng.integers(len(X));u=X[k]-X.mean(axis=0)+rng.normal(0,rng.choice([.018,.045,.10,.22]),3);u/=np.linalg.norm(u)
  start=X[np.argmax(X@u)]
  cons={'type':'ineq','fun':lambda x:1-((X-x)**2).sum(1),'jac':lambda x:2*(X-x)}
  ans=minimize(lambda x:-x@u,start,jac=lambda x:-u,method='SLSQP',constraints=cons,options={'ftol':3e-12,'maxiter':80})
  if ans.success and min(np.linalg.norm(X-ans.x,axis=1))>.00012:X=np.vstack((X,ans.x))
 return X
def minimum(X,lo=.888):
 p,v,ds=arrays(X);ds/=max(ds);choices=np.flatnonzero((ds>lo)&(ds<.95));choices=choices[np.argsort(ds[choices])]
 a=-1;b=len(choices)
 while b-a>1:
  j=(a+b)//2
  if solve(len(X),p[ds>=ds[choices[j]]])<0:a=j
  else:b=j
 return ds[choices[a]] if a>=0 else lo

def iteration(X,rng):
    X=X/max(pdist(X));initial=len(X)
    X=extend(X,rng,min(38,250-initial));n=len(X)
    p,v,ds=arrays(X);cut=minimum(X,lo=.875)
    edges=ds>=cut*max(ds)-3e-13
    if solve(n,p[edges])>=0:return None
    mask=np.ones(n,bool)
    for j in np.r_[rng.permutation(initial),np.arange(initial,n)]:
        mask[j]=False
        if solve(n,p[edges&mask[p].all(1)])>=0:mask[j]=True
    X=X[mask];edges=edges[mask[p].all(1)];p,v,ds=arrays(X)
    ids=np.flatnonzero(edges&(ds<.925))
    for j in ids[np.argsort(ds[ids]+rng.uniform(0,.006,len(ids)))]:
        edges[j]=False
        if solve(len(X),p[edges])>=0:edges[j]=True
    Y=optimize(X,edges,100)
    return Y,ratio(Y,edges)
if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser(description='Try a finite non-four-colourable graph near a saved point set.')
    p.add_argument('output',type=Path);p.add_argument('--iterations',type=int,default=20);p.add_argument('--seed',type=int,default=704)
    p.add_argument('--start',type=Path,default=Path(__file__).resolve().parents[1]/'witnesses/lower145.json')
    a=p.parse_args();assert not a.output.exists()
    doc=json.loads(a.start.read_text());X=np.array(doc['points'],float);X/=max(pdist(X))
    best=minimum(X,lo=.875);rng=np.random.default_rng(a.seed)
    for i in range(a.iterations):
        result=iteration(X,rng)
        if result is None:continue
        Y,score=result
        if score>best+1e-10:
            X=Y;best=score
            a.output.write_text(json.dumps({'points':np.rint(1e12*X).astype(np.int64).tolist()}))
            print('candidate',len(X),score,flush=True)
