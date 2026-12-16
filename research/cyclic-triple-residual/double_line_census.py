"""Enumerate all F13 plane double lines of the protected sextic."""
import sys
from itertools import product
from collections import Counter
import numpy as np
from nodal_source_filter import lines,grad
from pointed_source import symmetries
from nodal_dualizing import reduce_rows,kernel

def canonical(rows):
    return tuple(int(v) for v in reduce_rows(rows)[0].flat)
def families(centers):
    known=set()
    stats=Counter()
    for P in centers:
        for v in lines(P):
            L=np.array([P,v],dtype=int)
            base=canonical(L)
            if base in known:continue
            orb={canonical(L*np.array(g)%13) for g in symmetries()}
            known.update(orb)
            L=np.array(min(orb)).reshape(2,6)
            # Use the echelon complement so extensions label distinct planes.
            piv=reduce_rows(L)[1]
            free=[i for i in range(6) if i not in piv]
            vals=np.array([grad(*((L[0]*z+L[1])%13)) for z in range(6)])%13
            W=kernel(vals[:,free])
            stats['support lines']+=len(orb)
            for j in range(len(W)):
                for tail in product(range(13),repeat=len(W)-1-j):
                    I=np.zeros(6,dtype=int)
                    I[free]=np.array((0,)*j+(1,)+tail)@W%13
                    stats['double conics']+=len(orb)
                    print(*L.flat,*I,len(orb))
    print(stats,file=sys.stderr)
if __name__=='__main__':families(tuple(map(int,l.split())) for l in sys.stdin)
