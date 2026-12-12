"""Recompute the two colouring decisions from coordinates, ignoring the supplied proof trees."""
from itertools import combinations
import json
from pathlib import Path

def colourable(adj,k):
    n=len(adj)
    def visit(uncoloured, classes):
        if not uncoloured:
            return True
        best_key=None
        for v in uncoloured:
            options=[i for i,mask in enumerate(classes) if not adj[v]&mask]
            if not options:
                return False
            key=(len(options),-adj[v].bit_count(),v)
            if best_key is None or key<best_key:
                best_key=key
                chosen=v
                candidates=options
        remaining=uncoloured-{chosen}
        for c in candidates:
            updated=classes.copy()
            updated[c]|=1<<chosen
            if visit(remaining,updated):
                return True
            if not classes[c]:
                break  # All unused colour labels are interchangeable.
        return False
    return visit(set(range(n)),[0]*k)

def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for name in ('gale66','gale90','lower145'):
        doc=json.loads((Path(__file__).parent/'witnesses'/(name+'.json')).read_text())
        x=doc['points']
        lower=[0]*len(x)
        upper=[0]*len(x)
        for i,j in combinations(range(len(x)),2):
            z=sum((a-b)**2 for a,b in zip(x[i],x[j]))
            for adj,include in ((lower,z>=doc['critical_squared']),(upper,z>doc['critical_squared'])):
                if include:
                    adj[i]|=1<<j
                    adj[j]|=1<<i
        k=doc.get("parts",4)
        assert not colourable(lower,k)
        assert colourable(upper,k)
        print('PASS both fresh colouring decisions for',name,'with',k,'colours',flush=True)

if __name__=='__main__':main()
