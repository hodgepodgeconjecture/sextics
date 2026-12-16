"""Matching, descent and connected-cycle replay for cyclic-surface-regular.md."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod

import numpy as np

from cyclic_surface_conics import SPLITS, complement, word
from cyclic_surface_single import (B_HIT, G, S_HIT, VBOX, freq, neg, source,
                                   transform)


# Blocks (1,k) are four-coordinate Fermat surfaces.
# Blocks (-1,k) are resolutions of opposite-scaling quotients of curve products.
def options(h):
    c = tuple(1+x for x in h)
    for P in SPLITS:
        if freq(h, P):
            continue
        if len(P) == 2:
            for order in permutations(complement(P)):
                d = tuple(c[i] for i in order)
                # Also avoid the character trivial on scaling the first two slots.
                if d != neg(d) and (d[0]+d[1]) % 6:
                    yield 1, d, (P, order)
        else:
            for X in (P, complement(P)):
                for a, b in product(permutations(X), permutations(complement(X))):
                    d = tuple(c[i] for i in a+b)
                    if d[0] == d[3] and d != neg(d):
                        yield -1, d, (P, a+b)


def match():
    choices = {}
    for h in VBOX:
        choices[h] = [(t, k, min(d, neg(d)), d, geometry)
                      for t, d, geometry in sorted(set(options(h)))
                      for k in range(4 if t == 1 else 3)]
    owner, assignment = {}, {}

    def place(h, seen):
        for z in choices[h]:
            key = z[:3]
            if key in seen:
                continue
            seen.add(key)
            if key not in owner or place(owner[key], seen):
                owner[key] = h
                assignment[h] = z
                return True
        return False

    for h in sorted(VBOX, key=lambda m: (len(choices[m]), m)):
        if not place(h, set()):
            raise AssertionError(word(h))
    assert len(owner) == len(assignment) == 186
    assert len({(t, k, e) for t, k, _, d, _ in assignment.values()
                for e in (d, neg(d))}) == 372
    for h, z in assignment.items():
        assert z in choices[h]
    return assignment


def verify(assignment):
    blocks = [(1, k) for k in range(4)]+[(-1, k) for k in range(3)]
    count = Counter((t, k, sum(h)) for h, (t, k, *_) in assignment.items())
    rows = [[count[t, k, n] for n in (6, 12, 18)] for t, k in blocks]
    assert rows == [[3, 24, 3], [3, 23, 3], [3, 22, 3], [3, 20, 3],
                    [11, 10, 7], [10, 10, 4], [8, 10, 3]]
    print("Layers by block", rows)
    for h in (source, S_HIT, B_HIT):
        t, k, _, d, (P, order) = assignment[h]
        print(word(h), (t, k), word(d), word(P), word(order))
    assert assignment[source][3] == (1, 1, 4, 1, 1, 4)
    assert len({assignment[h][:2] for h in (source, S_HIT, B_HIT)}) == 3

    group = np.array(G)
    weights = np.array([4, 3, 1, 0, 1, 3])
    degree = 0
    for h, (t, _, _, d, (P, order)) in assignment.items():
        assert not freq(h, P)
        if t == 1:
            assert sorted(order) == list(complement(P))
            c = (h[P[0]]+1,)+d[:3]
        else:
            assert set(order[:3]) in (set(P), set(complement(P)))
            assert sorted(order) == list(range(6))
            assert d[0] == d[3]
            c = d[:2]+d[3:5]
        m = weights[group@c % 6]
        assert m[0] == 4
        expected = np.zeros((6,)*4, dtype=int)
        expected[(0,)*4] = 2*1296
        assert c != neg(c)
        expected[c] = expected[neg(c)] = 1296
        a, b = transform(m)
        assert np.array_equal(a, expected) and not b.any()
        degree += int(m.sum())
        if t == -1:
            M = m.reshape((6,)*4)
            assert np.array_equal(M, np.roll(M, (1, -1), axis=(0, 2)))
            edges = M.reshape(36, 36) > 0
            assert min(edges.sum(axis=0)) > 18 and min(edges.sum(axis=1)) > 18
            # Connector ratios change by zeta^(-2) under the quotient generator.
            assert {(-2*r) % 6 for r in range(6)} == {0, 2, 4}
            degree += 3*6

    # Start at 01 and link each new pair to an earlier one by a single swap.
    tree = {}
    for P in combinations(range(6), 2):
        if tree:
            Q = next(Q for Q in tree if len(set(P) & set(Q)) == 1)
            i, = set(Q)-set(P)
            j, = set(P)-set(Q)
            tree[P] = {slot if slot != j else i: u for slot, u in tree[Q].items()}
        else:
            tree[P] = {slot: slot for slot in complement(P)}
        assert sorted(tree[P]) == list(complement(P))
        assert sorted(tree[P].values()) == [2, 3, 4, 5]
    degree += len(tree)*6
    assert degree == 483516
    print("186 full transforms, 73 quotient checks, 15 linked pairs. Degree", degree)


def projection_counts():
    # Base exponent 0, 1, 2 in each of the seven pairs of defining equations.
    # Integrate H_i^2 to a_i. Leave missing hyperplanes as formal pairings.
    import sympy as sp
    x, H = sp.symbols("x H")
    a = sp.symbols("a0:7")
    choices = [sp.Poly((H+x)*(H+w*x), x, H).terms() for w in a]
    totals = Counter()
    for row in product(*choices):
        if sum(u for (u, v), c in row) != 2:
            continue
        missing = tuple(j for j, ((u, v), c) in enumerate(row) for _ in range(2-v))
        totals[missing] += prod(c*(a[j] if v == 2 else 1)
                                for j, ((u, v), c) in enumerate(row))
    assert len(totals) == 28
    for i in range(7):
        assert totals[i, i] == prod(a)
        for j in range(i+1, 7):
            assert totals[i, j] == ((1+a[i])*(1+a[j]) *
                                     prod(a[k] for k in range(7) if k not in (i, j)))
    print("Seven projection degrees and 21 mixed coefficients checked.")


if __name__ == "__main__":
    verify(match())
    projection_counts()
