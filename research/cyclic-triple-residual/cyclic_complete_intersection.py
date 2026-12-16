"""Genus-73 trace, arithmetic connectivity and the test for restoring u T^3 y w.

The imported record reader pins the hash, q and source of the original sextic.
All matrix calculations below are exact in F_19. See cyclic-complete-intersection.md
for the characteristic-zero lifting, including the statements about ramified arcs.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product

import numpy as np
import sympy as sp

from small_denominator_bound import add, echelon, monomials, polynomial, source, sub

P = 19
MOD = (3, 3, 2)
ZERO = (0, 0, 0)
DELTA = (0, 1, 0)
EXTRA = (0, 2, 0)
E = (1, 0, 3, 0, 1, 1)
DEGREES = (2, 2, 3, 3, 4, 4, 3, 3)
CHARS = (ZERO, (1, 0, 0), ZERO, (0, 0, 1), ZERO, (2, 0, 0), ZERO, (0, 0, 1))


def weight(m):
    return ((m[0] - m[5]) % 3, (m[3] - m[4]) % 3, sum(m[3:]) % 2)


def plus(a, b):
    return tuple((x + y) % k for x, y, k in zip(a, b, MOD))


def minus(a, b):
    return tuple((x - y) % k for x, y, k in zip(a, b, MOD))


@lru_cache(None)
def terms(d, h):
    return tuple(m for m in monomials(d) if weight(m) == h) if d >= 0 else ()


def check_graph():
    assert source == (3, 0, 0, 3, 0, 0) and weight(E) == EXTRA
    assert polynomial[E] == 5 and all(weight(m) == ZERO for m in polynomial if m != E)
    labels = {m for m in product(range(5), repeat=6)
              if sum(m) % 6 == 0 and weight(m) == weight(source)}
    assert [sum(sum(m) == d for m in labels) for d in (0, 6, 12, 18, 24)] == [0, 32, 104, 32, 0]
    moves = terms(6, ZERO)
    assert len(moves) == 38
    seen, front = set(), {source}
    levels = []
    while front:
        seen |= front
        levels.append(len(front))
        front = {n for a in front for e in moves for n in (add(a, e), sub(a, e))
                 if n in labels and n not in seen}
    assert seen == labels
    print('Connected 168-label graph, distances from the source:', levels)


def check_target_graphs():
    """Two other sets of independent Fermat velocities, both allowing the target."""
    from small_denominator_bound import weight as old_weight

    box = [a for a in product(range(5), repeat=6) if sum(a) % 6 == 0]

    def connected(labels, moves):
        seen, front = set(), {source}
        while front:
            seen |= front
            front = {n for a in front for e in moves for n in (add(a, e), sub(a, e))
                     if n in labels and n not in seen}
        return seen == labels

    large = {a for a in box if weight(a)[::2] == (0, 1)}
    assert [sum(sum(a) == d for a in large) for d in (6, 12, 18)] == [80, 304, 80]
    moves = [a for a in monomials(6) if weight(a)[::2] == (0, 0)]
    assert len(moves) == 92 and all(e in moves for e in polynomial)
    assert connected(large, moves)
    print('The 92-coefficient family through the protected point connects all 464 labels.')

    labels = {a for a in box if old_weight(a) == old_weight(source)}
    mixed = {a for a in polynomial if max(a) < 6}
    allowed = {a for a in box if sum(a) == 6 and old_weight(a) == ZERO}
    assert len(labels) == 186 and len(mixed) == 6 and len(allowed) == 41 and mixed <= allowed
    pairs = [(a, b) for a, b in combinations(sorted(allowed - mixed), 2)
             if connected(labels, mixed | {a, b})]
    a, b = (3, 3, 0, 0, 0, 0), (4, 0, 0, 1, 0, 1)
    assert pairs == [(a, b)] and connected(labels, (mixed - {E}) | {a, b})
    print('The unique connecting pair added to the six mixed shifts is 330000 and 400101.')
    print('Connectivity survives omitting 103011 from the velocities.')
    six = {tuple(map(int, s)) for s in ('000240', '013020', '103011', '103101', '303000', '400011')}
    assert six <= allowed and connected(labels, six)
    print('An independent six-velocity test also connects all 186 labels.')


def form(**kw):
    return {tuple(map(int, name[1:])): v % P for name, v in kw.items() if v % P}


def multiply(a, b):
    result = defaultdict(int)
    for m, c in a.items():
        for n, d in b.items():
            result[add(m, n)] += int(c) * int(d)
    return result


def pairing(a, b, count=8):
    result = defaultdict(int)
    for i in range(count):
        for m, c in multiply(a[i], b[i ^ 4]).items():
            result[m] += c
    return {m: c % P for m, c in result.items() if c % P}


def phi(a):
    return pairing(a, a, count=4)


def seed():
    # The two quadrics, two cubics and their four complementary factors.
    forms = (
        form(z000110=1, z020000=15, z011000=2, z002000=14),
        form(z000002=1, z110000=5, z101000=8),
        form(z300000=1, z030000=1, z021000=7, z012000=11),
        form(z000300=1, z000030=9, z110001=14),
        form(z000220=12, z020110=10, z011110=14, z002110=3, z310000=17,
             z200002=17, z013000=5, z040000=2, z031000=17, z022000=15, z004000=15),
        form(z000004=1, z110002=14, z101002=11, z220000=4, z211000=8, z202000=16),
        form(z300000=1, z030000=9, z021000=1, z012000=6, z003000=3),
        form(z000300=1, z000030=17, z110001=5),
    )
    for f, d, h in zip(forms, DEGREES, CHARS):
        assert set(f) <= set(terms(d, h))
    assert phi(forms) == {m: c * pow(7, -1, P) % P for m, c in polynomial.items() if m != E}
    return forms


def check_curve(f, lam=9, mu=17, c=14):
    t = sp.Symbol('t')

    def binary(i):
        return sp.Poly(sum(c * t**m[2] for m, c in f[i].items()
                           if m[0] == m[3] == m[4] == m[5] == 0), t, modulus=P)

    q, a, b = -binary(0), binary(2), binary(6)
    ell = sp.Poly(-f[1][(1, 1, 0, 0, 0, 0)] - t*f[1][(1, 0, 1, 0, 0, 0)], t, modulus=P)
    assert f[0][(0, 0, 0, 1, 1, 0)] == f[1][(0, 0, 0, 0, 0, 2)] == 1
    assert f[2][(3, 0, 0, 0, 0, 0)] == f[6][(3, 0, 0, 0, 0, 0)] == 1
    assert f[3] == form(z000300=1, z000030=lam, z110001=c)
    assert f[7] == form(z000300=1, z000030=mu, z110001=-c)
    # w^2 = u ell, u^3 = -a, xy = q. Test the two stages of the finite map to P^1.
    branch = a * ell
    disc = -branch * c**2 - q**3 * (4 * lam)
    assert branch.degree() == 3 and branch.gcd(branch.diff()).degree() == 0
    assert q.degree() == 2 and q.gcd(branch).degree() == 0
    assert disc.degree() == 6 and disc.gcd(disc.diff()).degree() == 0
    # At a common zero with g_2, g_3 we would have y^3 = n v u w, x^3 = m v u w.
    n = 2 * c * pow(mu - lam, -1, P) % P
    m = (-lam * n - c) % P
    assert (a-b).degree() == 3 and (a-b).gcd(q**3 + branch * (m*n)).degree() == 0
    print('Smooth curve of degree 36 and genus 73. The two complementary cubics cover it.')


def rank(a):
    return len(echelon(a, False, P)[1])


def solutions(m, rhs=None):
    """Return a kernel basis as rows or one solution with free coordinates zero."""
    if rhs is not None:
        reduced, pivots = echelon(np.column_stack([m, rhs]), True, P)
        assert m.shape[1] not in pivots
        x = np.zeros(m.shape[1], dtype=np.int64)
        x[pivots] = reduced[:len(pivots), -1]
        assert np.array_equal(m @ x % P, rhs)
        return x
    reduced, pivots = echelon(m, True, P)
    free = [j for j in range(m.shape[1]) if j not in pivots]
    basis = np.eye(m.shape[1], dtype=np.int64)[free]
    basis[:, pivots] = -reduced[:len(pivots), free].T % P
    assert not np.any(m @ basis.T % P)
    return basis


def vector(rows, f):
    assert set(f) <= set(rows)
    return np.array([f.get(m, 0) for m in rows], dtype=np.int64)


def block(f, h):
    # A column (i,m) varies slot i ^ 4 by z^m. All slots of f have delta-weight zero.
    rows = terms(6, h)
    cols = [(i, m) for i in range(8) for m in terms(6-DEGREES[i], minus(h, CHARS[i]))]
    matrix = np.column_stack([vector(rows, {add(m, n): c for n, c in f[i].items()})
                              for i, m in cols])
    return rows, cols, matrix


def unpack(cols, v):
    ans = [{} for _ in range(8)]
    for (i, m), c in zip(cols, v):
        if c:
            ans[i ^ 4][m] = int(c)
    return ans


def check_trace(f, vertical):
    # Multiples of f_0,...,f_3,g_2,g_3 in the degree-ten socle character.
    h = (1, 0, 1)
    rows = terms(10, h)
    columns = [vector(rows, {add(m, n): c for n, c in f[i].items()})
               for i in (0, 1, 2, 3, 6, 7)
               for m in terms(10-DEGREES[i], minus(h, CHARS[i]))]
    relations = np.column_stack(columns)
    assert relations.shape == (165, 340) and rank(relations) == 164
    a, b = vertical[11], vertical[6]
    numerator = defaultdict(int)
    for i, j, sign in ((0, 1, 1), (1, 0, -1)):
        for m, c in multiply(a[i], b[j]).items():
            numerator[add(m, source)] += sign*c
    assert rank(np.column_stack([relations, vector(rows, numerator)])) == 165
    print('Trace on u^3 x^3 is nonzero. Socle ranks 164 and 165.')


def koszul_ranks(f, h, cols, mat):
    koszul = []
    for a, b in combinations(range(8), 2):
        w = minus(h, plus(CHARS[a], CHARS[b]))
        for t in terms(6-DEGREES[a]-DEGREES[b], w):
            col = np.zeros(len(cols), dtype=np.int64)
            for m, c in f[b].items():
                col[cols.index((a, add(m, t)))] = c
            for m, c in f[a].items():
                col[cols.index((b, add(m, t)))] = -c
            koszul.append(col)
    basis = np.array(koszul, dtype=np.int64).reshape(-1, len(cols))
    assert not np.any(mat @ basis.T % P)
    return rank(mat), rank(basis)


def check_koszul(f):
    for k in (1, 2):
        total = np.zeros(4, dtype=int)
        for i, j in product(range(3), range(2)):
            h = (i, k, j)
            rows, cols, mat = block(f, h)
            r, s = koszul_ranks(f, h, cols, mat)
            assert r + s == len(cols)
            total += [len(rows), len(cols), r, s]
        assert total.tolist() == [141, 142, 129, 13]
        print(f'Delta weight {k} has 142 columns, rank 129 and 13 Koszul directions.')


def check_extension(f, vertical):
    rows, cols, mat = block(f, EXTRA)
    assert mat.shape == (27, 28) and rank(mat) == 25
    e = unpack(cols, solutions(mat, vector(rows, {E: 1})))
    assert pairing(f, e) == {E: 1}
    mixed = [vector(rows, pairing(e, v)) for v in vertical]
    assert rank(np.column_stack([mat, *mixed])) == 27
    print('First-order lift of u T^3 y w. Augmented differential rank 38 + 27 = 65.')
    rows, _, mat = block(f, DELTA)
    assert mat.shape == (27, 28) and rank(mat) == 25
    assert rank(np.column_stack([mat, vector(rows, phi(e))])) == 26
    print('Nonzero second obstruction. Target block ranks 25 and 26.')


if __name__ == '__main__':
    check_graph()
    check_target_graphs()
    factors = seed()
    check_curve(factors)
    _, columns, differential = block(factors, ZERO)
    assert differential.shape == (38, 52) and rank(differential) == 38
    motions = [unpack(columns, v) for v in solutions(differential)]
    assert len(motions) == 14 and all(not pairing(factors, v) for v in motions)
    print('Invariant differential rank 38, with 14 vertical tangent directions before quotienting.')
    check_trace(factors, motions)
    check_koszul(factors)
    check_extension(factors, motions)
