"""Check every accepted involution cubic directly against the pinned polynomial."""
from collections import Counter
import sys
from equivariant_twisted_cubics import matrix_for_base,modrank,np

counts=Counter()
seen=set()
for line in sys.stdin:
    row=tuple(map(int,line.split()))
    assert row not in seen
    seen.add(row)
    base=np.array(row,dtype=np.int64).reshape(6,4)
    assert modrank(base)==4
    J,A=matrix_for_base(base)
    rank=modrank(J)
    hit=modrank(np.column_stack((J,A)))>rank
    monomial=bool(np.all(np.count_nonzero(base,axis=1)==1))
    counts[rank,hit,monomial]+=1
assert counts=={(19,False,True):9,(19,False,False):9}
print('rank, source obstruction, coordinate-monomial:',counts)
