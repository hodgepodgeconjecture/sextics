"""Enumerate split line pairs at all F13 nodes, quotienting by the diagonal group."""
import sys
from itertools import combinations
from collections import Counter
import numpy as np
from nodal_source_filter import lines
from pointed_source import normalize, symmetries

def census(centers):
    count=Counter()
    for P in centers:
        V=lines(P)
        if len(V)<2:continue
        stabilizer=[g for g in symmetries() if normalize([a*b%13 for a,b in zip(g,P)])==P]
        seen=set()
        for aa,bb in combinations(V,2):
            A,B=tuple(map(int,aa)),tuple(map(int,bb))
            if (A,B) in seen or (B,A) in seen:continue
            orbit={tuple(sorted((normalize([a*b%13 for a,b in zip(g,A)]),normalize([a*b%13 for a,b in zip(g,B)])))) for g in stabilizer}
            seen.update(orbit)
            size=len(orbit)*18//len(stabilizer)
            active=any((P[0] or v[0]) and (P[3] or v[3]) for v in (A,B))
            count[bool(active)]+=size
            if active:print(*P,*A,*B,size)
    print(count,file=sys.stderr)
if __name__=='__main__':census(tuple(map(int,l.split())) for l in sys.stdin)
