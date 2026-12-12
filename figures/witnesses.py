"""Orthographic projections of the two integer witnesses in the paper."""
import json
from itertools import combinations
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def main(out):
    fig,axes=plt.subplots(1,2,figsize=(6.55,2.52))
    colours=['#0c5682','#ce572c','#068472','#805480']
    markers=['o','s','^','D']
    for ax,file,label in zip(axes,['lower145','gale66'],['145 points','66 points']):
        doc=json.loads((ROOT/'witnesses'/(file+'.json')).read_bytes())
        pts=doc['points'];col=doc['colouring_above'];L=doc['critical_squared']
        pairs=[(i,j) for i,j in combinations(range(len(pts)),2) if col[i]==col[j] and sum((a-b)**2 for a,b in zip(pts[i],pts[j]))==L]
        i,j=pairs[0]
        x=np.array(pts,float);x=(x-x.mean(0))/float(doc['diameter_squared'])**.5
        u=x[i]-x[j];u=u/np.linalg.norm(u)
        v=np.cross(u,np.eye(3)[np.argmin(np.abs(u))]);v/=np.linalg.norm(v)
        xy=np.c_[x@u,x@v];xy-=.5*(xy.min(0)+xy.max(0))
        ax.plot(xy[[i,j],0],xy[[i,j],1],ls=(0,(3,2)),lw=.95,color='#393939',zorder=1)
        for t in range(4):
            q=xy[np.array(col)==t]
            ax.scatter(*q.T,c=colours[t],s=17,marker=markers[t],linewidths=.34,edgecolors='white',zorder=3)
        ax.scatter(*xy[[i,j]].T,facecolors='none',edgecolors='#202328',s=57,lw=.85,zorder=4)
        ax.set(xlim=(-.55,.55),ylim=(-.55,.55),aspect='equal');ax.axis('off');ax.set_title(label,fontsize=11)
    fig.subplots_adjust(left=.01,right=.99,top=.88,bottom=.01,wspace=.04)
    fig.savefig(out,bbox_inches='tight',pad_inches=.03,metadata={'Author':'Anonymous','Title':'Four-colour witnesses'})
if __name__=='__main__':main(sys.argv[1])
