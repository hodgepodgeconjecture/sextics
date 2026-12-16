"""Deck subgroup and rank bounds for cyclic-surface-boundary.md."""
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

from cyclic_surface_conics import word
from cyclic_surface_periods import PROTECTED
from cyclic_surface_single import CENTERS, J, K4, K5, freq, neighbors


def product_characters():
    # Slots y4,y5,z1,z2,z4,z5. First two triples from Y4, last two from Y5.
    triples = ((0, 2, 4), (0, 3, 5), (1, 2, 5), (1, 3, 4))
    sextic = [d for d in product(range(1, 5), repeat=3) if sum(d) == 6]
    forms = np.zeros((40, 6), dtype=int)
    for k, triple in enumerate(triples):
        forms[10*k:10*k+10, triple] = sextic
    pairs = defaultdict(list)
    for k in (0, 20):
        for i, j in product(range(k, k+10), range(k+10, k+20)):
            pairs[tuple((forms[i]+forms[j]) % 6)].append((i, j))
    assert Counter(map(len, pairs.values())) == {1: 180, 2: 10}
    assert all((len(v) == 2) == (d[:2] == (0, 0)) for d, v in pairs.items())
    return forms, dict(sorted(pairs.items()))


def possible(h):
    """Use every active orbit. No reserved matches or root restrictions."""
    c = [v+1 for v in h]
    for K in CENTERS:
        r = freq(h, K)
        for i, j, P in [(None, None, K), *neighbors(K)]:
            if freq(h, P):
                continue
            d = c[:]
            if i is not None:
                d[i] = (d[i]-r) % 6
                d[j] = (d[j]+r) % 6
            e = (d[0]+d[3]) % 6
            yield (e if K == K4 else 0, e if K == K5 else 0) + tuple(d[u] for u in J)


def subspaces(p):
    """Each row space in F_p^5 once, by reduced echelon form."""
    for r in range(6):
        for piv in combinations(range(5), r):
            free = [(i, j) for i in range(r) for j in range(piv[i]+1, 5) if j not in piv]
            for values in product(range(p), repeat=len(free)):
                M = np.zeros((r, 5), dtype=int)
                for i, j in enumerate(piv):
                    M[i, j] = 1
                for (i, j), k in zip(free, values):
                    M[i, j] = k
                yield M


def invariant(p, chars):
    spaces = list(subspaces(p))
    masks = np.stack([np.all(M@chars[:, :5].T % p == 0, axis=0) for M in spaces])
    return spaces, masks


def matching(opts):
    owner = {}

    def place(h, seen):
        for v in sorted(opts[h]):
            if v in seen:
                continue
            seen.add(v)
            if v not in owner or place(owner[v], seen):
                owner[v] = h
                return True
        return False

    return sum(place(h, set()) for h in opts)


def candidates():
    forms, pairs = product_characters()
    chars = np.vstack((forms, list(pairs)))
    opts = {h: set(possible(h)) for h in PROTECTED}
    assert len(opts) == 67 and all(z and z <= pairs.keys() for z in opts.values())
    A, U = invariant(2, chars)
    B, V = invariant(3, chars)
    assert (len(A), len(B)) == (374, 2664)
    print("Subgroups tested", len(A)*len(B))
    # A product may have two presentations, either of which excludes it.
    a, b = np.array([v[0] for v in pairs.values()]).T
    c, d = np.array([v[-1] for v in pairs.values()]).T
    for i, u in enumerate(U):
        flags = V & u
        idx = np.flatnonzero(flags[:, 40:].sum(axis=1) >= 67)
        f = flags[idx]
        ok = f[:, 40:] & ~(f[:, a] & f[:, b]) & ~(f[:, c] & f[:, d])
        for k in np.flatnonzero(ok.sum(axis=1) >= 67):
            M, N = A[i], B[idx[k]]
            assert len(M)+len(N) == 1
            p, g = (2, M[0]) if len(M) else (3, N[0])
            left = {v for v, good in zip(pairs, ok[k]) if good}
            edges = {h: z & left for h, z in opts.items()}
            yield p, word(g), len(left), sum(not z for z in edges.values()), matching(edges)


if __name__ == "__main__":
    rows = sorted(candidates())
    assert Counter(row[0] for row in rows) == {2: 6, 3: 4}
    assert min(row[3] for row in rows) == 13
    assert max(row[4] for row in rows) == 47
    print("Order, generator, eligible, missing, maximum matching")
    for row in rows:
        print(*row)
