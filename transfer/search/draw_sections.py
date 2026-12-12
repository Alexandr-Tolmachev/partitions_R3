"""Recreate the three common-enclosure sections in the research note."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'atlas'))
from check_atlas import bound_rows

def clipped(poly,row,z):
    if not len(poly): return poly
    dist=poly@row[:2]+row[2]*z-row[3]
    new=[]
    for i,p in enumerate(poly):
        j=(i+1)%len(poly);q=poly[j]
        if dist[i]<=0:new.append(p)
        if (dist[i]<0<dist[j]) or (dist[j]<0<dist[i]):
            new.append(p+dist[i]/(dist[i]-dist[j])*(q-p))
    return np.array(new)

def main():
    name='o2.json';z=.1
    H=np.array(bound_rows(json.loads((root/'atlas/body'/name).read_bytes())),dtype=float)
    square=np.array([[-1,-1],[1,-1],[1,1],[-1,1]],float)
    body=square
    for row in H:body=clipped(body,row,z)
    colours=['#437a9b','#e2a35a','#86b7a3','#b586aa','#b7c58b','#83a9bf','#dfab9a','#9b9fb9','#d3c080','#89bcbc','#d99caa','#b1ab95']
    fig,axes=plt.subplots(1,3,figsize=(7.1,2.1))
    for k,ax in zip((4,11,12),axes):
        fs=np.array(json.loads((root/'atlas/scores'/f'k{k}.json').read_bytes())['scores'][name])
        for i,f in enumerate(fs):
            poly=body.copy()
            for g in fs:
                poly=clipped(poly,[*(g[:3]-f[:3]),f[3]-g[3]],z)
            if len(poly)>2:
                ax.add_patch(Polygon(poly,closed=True,facecolor=colours[i],edgecolor='white',linewidth=1))
        ax.add_patch(Polygon(body,closed=True,fill=False,edgecolor='#243846',linewidth=1.1))
        ax.set(xlim=(-.75,.58),ylim=(-.75,.58),aspect='equal');ax.axis('off');ax.set_title(f'$k={k}$',fontsize=11)
    fig.subplots_adjust(left=.01,right=.99,top=.88,bottom=.02,wspace=.10)
    fig.savefig(root/'common-sections.pdf',bbox_inches='tight',pad_inches=.03)
if __name__=='__main__':main()
