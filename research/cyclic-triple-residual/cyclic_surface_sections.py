"""All-degree motion count for two equivariant cuts on the fixed fourfold.

See cyclic-pencil-characters.md. The Newton coefficients are computed with
exact integers. This is a count of equations, with no transversality claim.
"""
from itertools import product
from math import comb

import numpy as np

from cyclic_pencil_characters import diagonal
from small_denominator_bound import add_weight as add, monomials, weight, weights


def sub(a,b):
    return tuple((i-j) % n for i,j,n in zip(a,b,(3,3,2)))


def cyclic(a):
    return {tuple(i*x % q for x,q in zip(a,(3,3,2))) for i in range(6)}


def annihilators():
    # The dual group is Z/3 x Z/6 so two generators suffice.
    return {frozenset(add(x,y) for x in cyclic(a) for y in cyclic(b))
            for a,b in product(weights,repeat=2)}


# Steps in p and q-p are six. The largest sampled p+q is 2*36+30.
SERIES = np.array([[comb(max((j-h)//6+4,0),4) if (j-h) % 6 == 0 else 0
                    for h in range(31)] for j in range(103)], dtype=np.int64)
NEWTON = np.array([[(-1)**(i-j)*comb(i,j) if i>=j else 0 for j in range(5)]
                   for i in range(5)], dtype=np.int64)
BOX = [(sum(m),weight(m)) for m in product(range(6),repeat=6)]
SMALL = {p: [(m,weight(m)) for m in monomials(p)] for p in range(1,7)}


def count(group):
    c = {v:min(add(v,u) for u in group) for v in weights}
    chars = sorted(set(c.values()))
    S = {v:np.zeros(31,dtype=np.int64) for v in chars}
    for n,w in BOX:
        S[c[w]][n] += 1
    S = {v:SERIES@coeffs for v,coeffs in S.items()}

    # For a smooth moving first cut the character space cannot be
    # divisible by one fixed coordinate. Test this only at fixed small p.
    possible = set()
    for p in range(1,7):
        for v in chars:
            terms = [m for m,w in SMALL[p] if c[w]==v]
            if terms and not any(min(col)>0 for col in zip(*terms)):
                possible.add((p,v))
    total = skipped = exceptions = 0
    for h,k in product(chars,repeat=2):
        l = c[sub(k,h)]
        targets = {c[add(add(h,k),t)] for t in [(0,0,1),(1,0,1)]}
        for p in range(1,13):
            for gap in range(7):
                total += 1
                left = S[h][p]-1-int(gap==0 and h==k)
                if p<=6 and (left<=0 or (p,h) not in possible):
                    skipped += 1
                    continue
                P = p+6*np.arange(5)[:,None]*(p>6)
                T = gap+6*np.arange(5)[None,:]*(gap>0)
                Q = P+T
                L = S[h][P]-1-int(gap==0 and h==k)
                R = S[k][Q]-S[l][T]-1
                cost = sum(S[z][P+Q]-S[c[sub(z,h)]][Q]-S[c[sub(z,k)]][P]
                           +S[c[sub(sub(z,h),k)]][0] for z in targets)
                D = NEWTON@(L+R-cost)@NEWTON.T
                assert D[1:,:].max()<=0 and D[0,1:].max()<=0
                if D[0,0]>0:
                    exceptions += 1
                    assert p<=6 and R[0,0]<=0
                    if gap:
                        assert D[0,0]+D[0,1]<=0
    return np.array([total,skipped,exceptions])


if __name__ == "__main__":
    diagonal()
    groups = annihilators()
    assert len(groups)==12
    total, skipped, exceptions = sum(count(g) for g in groups)
    assert total == 84*(18**2+9**2+4*6**2+4*3**2+2**2+1)
    print(len(groups), "subgroups and", total, "degree and character cases.")
    print(skipped, "discarded at fixed first degree.", exceptions, "positive constants.")
    print("All unfrozen smooth candidates have motions minus Hodge conditions <= 0.")
