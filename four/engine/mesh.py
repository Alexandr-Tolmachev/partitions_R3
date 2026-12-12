"""Barycentric subdivision of the boundary before colouring."""
from math import lcm
import exact as E

def average(points):
    den=lcm(*(p[3] for p in points))
    return E.normalize((*[sum(p[i]*(den//p[3]) for p in points) for i in range(3)],len(points)*den))

def boundary(faces):
    v, cycles, old_edges=E.surface(faces)
    points=list(v)
    mid={}
    for a,b in old_edges:
        mid[a,b]=len(points)
        points.append(average([v[a],v[b]]))
    triangles={}
    for row,face in sorted(cycles.items()):
        j=len(points)
        points.append(average([v[i] for i in face]))
        for a,b in zip(face,face[1:]+face[:1]):
            k=mid[tuple(sorted([a,b]))]
            triangles[len(triangles)]=[a,k,j]
            triangles[len(triangles)]=[k,b,j]
    edges=sorted({tuple(sorted([a,b])) for f in triangles.values() for a,b in zip(f,f[1:]+f[:1])})
    return points,triangles,edges
