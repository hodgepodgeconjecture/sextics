"""Exact jets for cyclic-surface-tensor.md. Run with assertions enabled."""
from collections import defaultdict
from functools import lru_cache
from math import prod

import numpy as np

from cyclic_surface_conics import word
from cyclic_surface_grids import label
from cyclic_surface_periods import BOX, V, DUAL, weight, MOVES, source
from small_denominator_bound import echelon


def layers(sector):
    return [[h for h in BOX if weight(h) == sector and sum(h) == 6*i] for i in (1, 2, 3)]


def velocity(slope):
    S, B = MOVES
    G = {m: S.get(m, 0)+slope*B.get(m, 0) for m in S.keys() | B.keys()}
    return {m: a for m, a in G.items() if a}


def powers(G, n):
    result = [{(0,)*6: 1}]
    for _ in range(n):
        Q = defaultdict(int)
        for u, a in result[-1].items():
            for v, b in G.items():
                Q[tuple(x+y for x, y in zip(u, v))] += a*b
        result.append(Q)
    return result


@lru_cache(None)
def factor(x):
    return prod(x % 6+1+6*j for j in range(x//6))


def block(initial, target, P):
    """Integer numerator, omitting k! and 6 for every reduction."""
    pos = {h: i for i, h in enumerate(target)}
    rows = [[0]*len(initial) for h in target]
    for j, h in enumerate(initial):
        for m, coefficient in P.items():
            u = tuple(x+y for x, y in zip(h, m))
            i = pos.get(tuple(x % 6 for x in u))
            if i is not None:
                rows[i][j] += coefficient*prod(factor(x) for x in u)
    return rows


def rank(matrix, p):
    return len(echelon(matrix, prime=p)[1])


def cubic(L, P):
    """36 times the cubic term of 2B-WA for the line F0-tG."""
    def D(i, j, k):
        return np.array(block(L[j], L[i], P[k]), dtype=object)

    X, Y = D(1, 0, 1), D(2, 1, 1)
    U, V1 = D(0, 0, 1), D(1, 1, 1)
    X2 = D(1, 0, 2)-2*X@U
    Y2 = D(2, 1, 2)-2*Y@V1
    assert np.array_equal(D(2, 0, 2), Y@X)
    B3 = D(2, 0, 3)-3*Y@X@U
    defect = 2*B3-3*(Y@X2+Y2@X)
    # A separate formula from differentiating the filtration graphs.
    assert np.array_equal(defect, Y@X2-Y2@X)
    return defect


def osculation(L, P):
    """Top-layer sections in the conjugate sector through order seven."""
    target = sum(L, [])
    result = []
    for k, polynomial in enumerate(P):
        T = block(L[0], target, polynomial)
        # Scale the coefficient of t^k uniformly by k! 6^k.
        for h, row in zip(target, T):
            row[:] = [x*6**(sum(h)//6-1) for x in row]
        result.append(np.array(T, dtype=object))
    return result


def prime_checks(defect, jets, primes):
    for p in primes:
        assert rank(np.array(defect % p, dtype=np.int64), p) == 26
        a = np.array(np.hstack(jets) % p, dtype=np.int64)
        ranks = [rank(a[:, :26*(k+1)], p) for k in range(8)]
        assert ranks == [26, 52, 78, 104, 130, 156, 182, 186]
        print("Prime", p, "cubic rank 26, conjugate cumulative ranks", ranks)


def run():
    L, R = layers(V), layers(DUAL)
    assert [len(a) for a in L] == [41, 119, 26]
    assert [len(a) for a in R] == [26, 119, 41]
    assert source == label("300300")
    for slope in (0, 1):
        P = powers(velocity(slope), 7)
        defect = cubic(L, P)
        entries = {word(h): int(x) for h, x in zip(L[2], defect[:, L[0].index(source)]) if x}
        if slope == 0:
            assert entries == {"313443": 6, "423441": 6}
        else:
            assert entries == {"043443": -6, "423441": 6, "443304": -6, "443421": -6}
        print("Slope", slope, "scaled source column", entries)
        prime_checks(defect, osculation(R, P), (101, 109))


if __name__ == "__main__":
    run()
