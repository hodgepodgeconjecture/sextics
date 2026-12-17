
"""Irreducibility on the degree-three covering summand and the 37 normal directions.

Exact Taylor rows and two modular rank checks. See cyclic-prym-cubic-locus.md.
Prepared with OpenAI Codex assistance.
"""
from collections import Counter
from itertools import product

import numpy as np
import sympy as sp

from cyclic_prym_line import rank, taylor_rows
from small_denominator_bound import add, axes, monomials, polynomial, source, weight


def sectors():
    u, v, T, x, y, w = axes
    velocity = {a: 1 for a in polynomial if max(a) < 6}
    assert all(weight(a) == (0, 0, 0) for a in polynomial)
    assert source == (3, 0, 0, 3, 0, 0)
    L = u**3 + u*y*w + v*x*y
    M = u**3*v*x*y + u**2*x*y*w**2 + u*v*y**3*w
    assert velocity == sp.Poly(T**3*L+M, *axes).as_dict()
    assert polynomial == sp.Poly(7*sum(z**6 for z in axes)+5*(T**3*L+M), *axes).as_dict()
    assert sp.diff(L, v) == x*y and sp.diff(M, v) == u**3*x*y + u*y**3*w

    def block(r):
        return [[m for m in product(range(5), repeat=6)
                 if sum(m) == d and weight(m) == (r, 0, 1)]
                for d in (6, 12, 18)]

    plus, minus, fixed = [block(r) for r in range(3)]
    assert [list(map(len, b)) for b in (plus, minus, fixed)] == [
        [41, 119, 26], [26, 119, 41], [13, 66, 13]]
    assert source in plus[0] and all(m[2] == 2 for s in fixed for m in s)
    return fixed, velocity


def cubic_tangent(fixed):
    # At Fermat the 55 directions are disjoint sets of monomials.
    labels = [a for a in monomials(6) if weight(a)[1:] == (0, 0)]
    assert [sum(a[2] == j for a in labels) for j in range(7)] == [41, 23, 15, 7, 4, 1, 1]
    tangent = {a for a in labels if a[2] not in (1, 2)} | {(0, 5, 1, 0, 0, 0)}
    assert len(tangent) == 55
    normal = set(labels) - tangent
    assert len(normal) == 37
    assert Counter(a[2] for a in normal) == {1: 22, 2: 15}
    assert all(max(a) <= 4 for a in normal)
    counts = Counter()
    occupied = set()
    for a in sorted(normal):
        hits = [(m, add(m, a)) for m in fixed[0] if max(add(m, a)) <= 4]
        assert hits
        for m, n in hits:
            assert sum(n) == 12 and weight(n) in ((0, 0, 1), (1, 0, 1))
            assert (m, n) not in occupied
            occupied.add((m, n))
        counts[len(hits)] += 1
    assert counts == {5: 1, 6: 4, 8: 1, 9: 3, 10: 13, 11: 7, 12: 6, 13: 2}
    for a in tangent:
        assert all(max(add(m, a)) > 4 or weight(add(m, a)) == (2, 0, 1)
                   for m in fixed[0])
    print("Cubic tangent 55, normal 37, multiplication ranks", dict(sorted(counts.items())))


def taylor_check(fixed, velocity):
    m, b, n = map(len, fixed)
    assert m == n == 13 and b == 66
    rows = taylor_rows((fixed, velocity), 6)
    I = np.eye(m, dtype=np.int64)
    for p in (101, 109):
        data = [np.asarray(r % p, dtype=np.int64) for r in rows]
        middle = [rank(np.vstack(data[:j])[:, :b], p) for j in range(1, 7)]
        assert middle == [13, 26, 39, 52, 65, 66]
        ends = [r[:, b:] for r in data]
        # Flatten by rows. Each block is the map (A,C) -> A E_j - E_j C.
        system = [np.hstack((np.kron(I, e.T), -np.kron(e, I))) for e in ends]
        scalar = np.tile(I.ravel(), 2)
        assert all(not np.any(r @ scalar % p) for r in system)
        ranks = [rank(np.vstack(system[:j]), p) for j in range(1, 7)]
        assert ranks == [0, 120, 252, 336, 337, 337]
        print(p, "middle", middle, "end constraints", ranks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    W, S = sectors()
    cubic_tangent(W)
    taylor_check(W, S)
