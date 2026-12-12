from search import arrays,solve
from scipy.spatial.distance import pdist
import numpy as np
import ctypes as C
from pathlib import Path
import sys
lib=C.CDLL(str(Path(__file__).with_name('colour.so')));lib.getcolor.argtypes=[C.c_int,C.c_int,C.c_void_p,C.c_void_p];lib.getcolor.restype=C.c_longlong
def coloring(n,edges):
    e=np.ascontiguousarray(edges,dtype=np.int32);answer=np.zeros(n,dtype=np.int32)
    result=lib.getcolor(n,len(e),e.ctypes.data,answer.ctypes.data)
    assert result>0 and (answer[e[:,0]]!=answer[e[:,1]]).all()
    return answer
from itertools import combinations
from math import isqrt
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import finite_checker as exact
def refutation(adj):
 n=len(adj);clique=[]
 for _ in range(4):
  candidates=set(range(n))-set(clique)
  for v in clique:candidates &= adj[v]
  if not candidates:break
  v=max(candidates,key=lambda x:(len(adj[x]&candidates),len(adj[x]),-x));clique.append(v)
 def rec(fixed):
  forced=[]
  while True:
   pending=set(range(n))-fixed.keys();assert pending
   poss={i:set(range(4))-{fixed[j] for j in adj[i]&fixed.keys()} for i in pending}
   i=min(pending,key=lambda x:(len(poss[x]),-len(pending&adj[x]),x));allowed=sorted(poss[i])
   if len(allowed)!=1:break
   fixed[i]=allowed[0];forced.append(i)
  return [forced,i,[rec({**fixed,i:c}) for c in allowed]]
 return clique,rec({v:i for i,v in enumerate(clique)})
def finish(filename,output):
 A=json.loads(Path(filename).read_text())['points'];n=len(A);p=np.array(list(combinations(range(n),2)));ds=[exact.distance(A[i],A[j]) for i,j in p];values=sorted(set(ds));D=max(values);lo=0;hi=len(values)
 while hi-lo>1:
  m=(lo+hi)//2;e=p[[v>=values[m] for v in ds]]
  if solve(n,e)<0:lo=m
  else:hi=m
 L=values[lo];adj=[set() for _ in A]
 for (i,j),z in zip(p.tolist(),ds):
  if z>=L:adj[i].add(j);adj[j].add(i)
 clique,ref=refutation(adj);col=coloring(n,p[[z>L for z in ds]]).tolist()
 dec=isqrt(L*10**20//D)
 if dec**2*D==L*10**20:dec-=1
 obj=dict(points=A,decimal_coordinate_scale=10**12,diameter_squared=D,critical_squared=L,lower_decimal='0.%010d'%dec,clique=clique,refutation=ref,colouring_above=col)
 out=Path(output);assert not out.exists();out.write_text(json.dumps(obj,separators=(',',':'))+'\n');exact.verify(out)
if __name__=='__main__':
 if len(sys.argv)!=3:raise SystemExit('Usage: python certify.py candidate.json certificate.json')
 finish(sys.argv[1],sys.argv[2])
