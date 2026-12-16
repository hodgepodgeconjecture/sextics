"""Exact matching and Fourier replay for cyclic-surface-single.md."""
from collections import Counter, defaultdict
from itertools import product

import numpy as np

from cyclic_surface_conics import complement, word
from cyclic_surface_double_stars import freq, split
from cyclic_surface_grids import label, ROOTS
from cyclic_surface_periods import BOX, DUAL, MOVES, V, weight, source
from cyclic_surface_stars import blocks

I = (0, 3)
J = complement(I)
K4, K5 = (0, 1, 4), (0, 1, 5)
CENTERS = (I, K4, K5)
VBOX = [h for h in BOX if weight(h) == V]
S_HIT, B_HIT = label("313410"), label("430401")
PIN = {source: (K4, K5), S_HIT: (K5, (0, 4)), B_HIT: (K5, (0, 3, 5))}
G = list(product(range(6), repeat=4))


def neighbors(K):
    if K == I:
        for i, j in product(I, J):
            yield i, j, split({i, j})
    else:
        for i, j in product(K, complement(K)):
            P = split({i, j})
            if P != I:
                yield i, j, P
            yield i, j, split(set(K) ^ {i, j})


def orbits():
    for K in CENTERS:
        yield K, K
        for _, _, P in neighbors(K):
            yield K, P


def neg(d):
    return tuple(-t % 6 for t in d)


def options(h):
    # Character order on the common cover is y4,y5,z1,z2,z4,z5.
    c = tuple(u+1 for u in h)
    for K in CENTERS:
        r = freq(h, K)
        for i, j, P in [(None, None, K), *neighbors(K)]:
            if freq(h, P):
                continue
            d = list(c)
            if i is not None:
                d[i] = (d[i]-r) % 6
                d[j] = (d[j]+r) % 6
            assert sum(d[u] for u in K) % 6 == 0
            e = (d[0]+d[3]) % 6
            if K != I and not e:
                continue
            chi = (e if K == K4 else 0, e if K == K5 else 0) + tuple(d[u] for u in J)
            assert sum(chi) % 6 == 0
            if chi != neg(chi) and (h not in PIN or PIN[h] == (K, P)):
                yield (K, P), chi


def match():
    """One distinct pair of conjugate characters per protected label."""
    edges = {h: sorted(options(h)) for h in VBOX}
    owner, assignment = {}, {}

    def place(h, seen):
        for orbit, d in edges[h]:
            key = min(d, neg(d))
            if key in seen:
                continue
            seen.add(key)
            if key not in owner or place(owner[key], seen):
                owner[key] = h
                assignment[h] = orbit, d
                return True
        return False

    for h in sorted(VBOX, key=lambda m: (len(edges[m]), m)):
        if not place(h, set()):
            raise AssertionError(f"No matching at {word(h)}")
    assert len(owner) == len(assignment) == len(VBOX) == 186
    assert len({e for orbit, d in assignment.values() for e in (d, neg(d))}) == 372
    assert all(assignment[h] in edges[h] for h in VBOX)
    counts = Counter((word(K), sum(h)//6) for h, ((K, _), _) in assignment.items())
    assert [[counts[word(K), d] for d in (1, 2, 3)] for K in CENTERS] == [
        [3, 16, 0], [30, 69, 18], [8, 34, 8]]
    print("Distinct conjugate pairs by center and layer", sorted(counts.items()))
    return assignment


def connectivity():
    assert len(set(orbits())) == len(list(orbits())) == 45
    for K in CENTERS:
        # For K4 and K5 the common orbit I supplies the missing neighbor.
        leaves = [P for i, j, P in neighbors(K)]
        if K != I:
            leaves.append(I)
            assert sorted(leaves) == sorted(blocks(K))
        else:
            # The two triples also attach to I.
            leaves.extend((K4, K5))
        assert set(leaves) <= set(blocks(K))
        reached = {(0,)*4}
        for P in leaves:
            step = tuple(int(i in P)-int(T[-1] in P)
                         for T in (K, complement(K)) for i in T[:-1])
            reached = {tuple((x+j*t) % 6 for x, t in zip(g, step))
                       for g in reached for j in range(6)}
        assert reached == set(G)
    print("The torus switches reach all 1,296 translates at each center.")


def transform(m):
    """Full four-dimensional transform over Z[zeta], with positive phase."""
    index = np.arange(6)
    a, b = np.moveaxis(np.array(ROOTS)[np.outer(index, index) % 6], -1, 0)
    r, s = m.reshape((6,)*4), np.zeros((6,)*4, dtype=np.int64)
    for i in range(4):
        r, s = np.moveaxis(r, i, -1), np.moveaxis(s, i, -1)
        r, s = r@a-s@b, r@b+s@(a+b)
        r, s = np.moveaxis(r, -1, i), np.moveaxis(s, -1, i)
    return r, s


def fourier(assignment):
    assigned = defaultdict(list)
    for h, (orbit, d) in assignment.items():
        assigned[orbit].append(h)
    trace = np.array([2*a+b for a, b in ROOTS])
    group = np.array(G)
    total = 0
    covered = set()
    for orbit in orbits():
        _, P = orbit
        labels = assigned[orbit]
        m = np.full(len(G), 1+2*len(labels), dtype=np.int64)
        expected = np.zeros((6,)*4, dtype=np.int64)
        expected[(0,)*4] = int(m.sum())
        for h in labels:
            assert not freq(h, P)
            c = tuple(h[i]+1 for T in (P, complement(P)) for i in T[:-1])
            m += trace[group@c % 6]
            for k in (c, neg(c)):
                assert not expected[k]
                expected[k] = len(G)
            covered.update((h, tuple(4-u for u in h)))
        assert m.min() > 0
        r, s = transform(m)
        assert np.array_equal(r, expected) and not s.any()
        total += int(m.sum())
    assert set(assigned) <= set(orbits()) and total == (45+372)*len(G)
    assert covered == {h for h in BOX if weight(h) in (V, DUAL)}
    print("All 45 transforms verified. Cycle degree", total, "and scalar", -36*len(G)**2)


def directions(assignment):
    assert source == label("300300")
    assert all(assignment[h][0] == orbit for h, orbit in PIN.items())
    a = assignment[source][1]
    assert a == (2, 0, 1, 1, 1, 1)
    assert assignment[S_HIT][1] == label("022431")
    assert assignment[B_HIT][1] == label("035112")
    matrix = [[move.get(tuple(y-x for x, y in zip(source, h)), 0)
               for move in MOVES] for h in (S_HIT, B_HIT)]
    assert matrix == [[1, 0], [0, 1]]
    print("Pinned source and derivative characters",
          [(word(h), word(assignment[h][1])) for h in PIN], "derivative minor", matrix)


if __name__ == "__main__":
    connectivity()
    witness = match()
    fourier(witness)
    directions(witness)
