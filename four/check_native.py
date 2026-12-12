"""Exact alternative checker for all replacements, with a choice of two vertex algorithms."""
import sys,ctypes as C,gzip,json,hashlib,argparse
from pathlib import Path
from multiprocessing import Pool
from fractions import Fraction
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT/'engine'))
import surface as v, exact as E
I=C.c_int64;P=C.POINTER(I);standard=v.check
def array(z):return (I*len(z))(*z)
def setup(kind):
 global D
 D=C.CDLL(str(ROOT/'engine'/('leaf'+kind+'.so')))
 D.vertices.argtypes=[C.c_int,P,C.c_int,P];D.score.argtypes=[C.c_int,P,C.c_int,C.c_char_p,C.c_int,P,C.c_int,P,P];D.score.restype=I
 E.body=faces;v.check=check
def faces(rows):
 planes=list(dict.fromkeys([tuple(r) for r in rows]+[tuple(s*int(i==j) for i in range(3))+(E.S,) for j in range(3) for s in (-1,1)]))
 arr=array([x for r in planes for x in r]);buf=(I*(16*len(planes)))()
 n=D.vertices(len(planes),arr,len(planes)*4,buf);assert n>=4
 points=[tuple(buf[i:i+4]) for i in range(0,4*n,4)];out={}
 for row in planes:
  f=[p for p in points if not E.side(row,p)]
  if len(f)>=3:
   hull=E.polygon(f,row)
   if len(hull)>=3 and not any(set(hull)==set(other) for other in out.values()):out[row]=hull
 return out
def check(n,allowed,parts=4):
 if 'rows' not in n or n.get('mesh') or parts!=4 or not isinstance(n.get('o'),str):return standard(n,allowed,parts)
 for *a,b in n['rows']:assert allowed[tuple(a)]<=b
 rows=n['rows'];f=n['f'];e=n['e'];cols=n['o'].encode();assert parts==4
 z=D.score(len(rows),array([x for r in rows for x in r]),len(cols),cols,len(e),array(e),len(f),array([x for q in f for x in q]),array(n.get('apex',[0,0,0])))
 if z<0:return standard(n,allowed,parts)
 return z,1
