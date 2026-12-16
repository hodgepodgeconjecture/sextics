"""Exact checks for cyclic-surface-double-stars.md. Run with assertions enabled."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from typing import NamedTuple

import sympy as sp

from cyclic_surface_conics import SPLITS, complement
from cyclic_surface_grids import ROOTS, label, norm, restrict, shifts
from cyclic_surface_periods import BOX, EVEN, OMEGA, CONJ, V, weight
from cyclic_surface_stars import SIGNAL, blocks, paired, psd

MIDDLE = [h for h in BOX if sum(h) == 12 and weight(h) == OMEGA]
TESTS = EVEN + MIDDLE
PLUS = "010443 113331 313113 340113 430221 443001"
MINUS = "010113 023223 113421 313203 340443 410001 443331"
COEFF = {label(h): n for s, n in ((PLUS, 1), (MINUS, -1)) for h in s.split()}
QUADRICS = {label(h): n for n, words in (
    (1, "223122 313113 430014 430104"),
    (-1, "010410 223302 430344 430434 443304")) for h in words.split()}
PAIRS = [(I, K) for I, K in combinations(SPLITS, 2) if K in blocks(I)]


@lru_cache(None)
def freq(h, I):
    return sum(h[i]+1 for i in I) % 6


def split(A):
    S = tuple(sorted(A))
    if S not in SPLITS:
        S = complement(S)
    assert S in SPLITS
    return S


def chains():
    masks = {I: sum(1 << i for i, h in enumerate(EVEN) if not freq(h, I))
             for I in SPLITS}
    count = passed = 0
    for I, K in PAIRS:
        for P, Q in product(blocks(I), blocks(K)):
            count += 1
            once = twice = 0
            for S in (P, I, K, Q):
                twice |= once & masks[S]
                once |= masks[S]
            if once == twice:
                assert (P, Q) == (K, I)
                passed += 1
    assert (count, passed) == (49020, 195)
    print(count, "split lists for the path,", passed, "alternating survivors.")


def orient(I, K):
    if len(set(I) & set(K)) != 1:
        K = complement(K)
    a, = set(I) & set(K)
    return I, K, a, split(set(I) ^ set(K))


class Cut(NamedTuple):
    center: tuple
    slot: int
    take: tuple
    P: tuple
    Q: tuple


def cut(L, i, T):
    assert i in L and set(T) < set(complement(L))
    return Cut(L, i, tuple(sorted(T)), split({i} | set(T)),
               split((set(L)-{i}) | set(T)))


def groups(I, K, a, B, C, D):
    """Match nonconstant ratios, orienting each center separately for each cut."""
    if len(I) == len(K) == 2:
        for n in (1, 2):
            for T in combinations(D, n):
                yield cut(I, a, T), cut(K, a, T)
    elif len(I) == len(K) == 3:
        d, = D
        swap = {a: d, d: a}
        for i, j in product(I, complement(I)):
            if (i, j) != (a, d):
                yield (cut(I, i, (j,)),
                       cut(complement(K), swap.get(i, i), (swap.get(j, j),)))
    else:
        assert (len(I), len(K)) == (2, 3)
        b, = B
        for j in D:
            yield cut(I, a, (j,)), cut(K, a, (j,))
        for j in C:
            yield cut(I, b, (j,)), cut(complement(K), b, (j,))
        for j in D:
            yield (cut(I, a, (C[0], j)),)
        for i, j in product(C, D):
            yield (cut(K, i, (j,)),)


def prepare(A, Z):
    I, K, a, H = orient(A, Z)
    B, C = sorted(set(I)-{a}), sorted(set(K)-{a})
    D = complement(I+K)
    variable = set().union(*(U for U in (B, C, D) if len(U) > 1))
    pairs = list(groups(I, K, a, B, C, D))
    sides = []
    for S, other in ((A, Z), (Z, A)):
        leaves = [P for P in blocks(S) if P not in (other, H)]
        cuts = [c for g in pairs for c in g if split(c.center) == S]
        assert len(cuts)*2 == len(leaves)
        assert sorted(leaves) == sorted(P for c in cuts for P in (c.P, c.Q))
        sides.append(leaves)

    # A root for the sum on T contributes one generator. For a constant
    # singleton cell its generator is omitted. Check even order-two characters.
    def direction(c, r):
        out = []
        if set(c.take) <= variable:
            out.append((c.take, r))
        else:
            assert len(c.take) == 1
        if c.slot in variable:
            out.append(((c.slot,), 6-r))
        return tuple(sorted(out))

    seen = set()
    for g in pairs:
        for r in range(1, 6):
            key, = {direction(c, r) for c in g}
            assert key and key not in seen
            seen.add(key)
    return (I, K, a, H, *sides), pairs


def central_rows(h, data):
    """Twice the real part and 2/sqrt(3) times the imaginary part."""
    I, K, a, H, left, right = data
    x, y, t = freq(h, I), freq(h, K), h[a]+1
    z = freq(h, H)
    assert (z == 0) == ((x+y-2*t) % 6 == 0)
    p = t if x and not y else 3
    coeffs = []
    for hit, phase, step in ((x, 0, y), (y, 3, x), (z, p, x), (z, p+y-t, y)):
        for j in range(6):
            coeffs.append((0, 0) if hit else ROOTS[(phase+j*step) % 6])
    for hit, sign, leaves in ((x, -1, left), (y, 1, right)):
        coeffs.extend((sign if not hit and not freq(h, P) else 0, 0) for P in leaves)
    for factor, row in ((1, tuple(2*u+v for u, v in coeffs)),
                        (3, tuple(v for u, v in coeffs))):
        if any(row):
            yield factor, row


def leaf_rows(h, group, k):
    def side(c):
        r = freq(h, c.center)
        if min(r, 6-r) != k:
            return r, (0, 0)
        p, q = int(not freq(h, c.P)), int(not freq(h, c.Q))
        if p and q:
            t = h[c.slot]+1
            assert k == 2 and 2*t % 6 == r
            q = 1 if t % 2 else -1
        return r, (p, q)

    x, u = side(group[0])
    if len(group) == 1:
        if any(u):
            yield 1, u
        return
    y, v = side(group[1])
    if x == y:
        assert u == v
        if any(u):
            yield 1, u+tuple(-b for b in v)
    else:
        if any(u):
            yield 1, u+(0, 0)
        if any(v):
            yield 1, (0, 0)+v


def verify(rows, width, coeff=COEFF, tests=TESTS):
    equations = {row for h in tests for _, row in rows(h)}
    E = sp.Matrix(sorted(equations)) if equations else sp.zeros(0, width)
    basis = E.nullspace()
    if not basis:
        return 0, 0
    N = sp.Matrix.hstack(*basis)
    assert N.rows == width and (E*N).is_zero_matrix
    Q = sp.zeros(N.cols)
    for h, sign in coeff.items():
        for factor, row in rows(h):
            r = sp.Matrix([row])*N
            Q += sign*factor*r.T*r
    return N.cols, psd(Q)


def quadrics():
    """Full quadrics sharing one line, with an independent inequality."""
    assert all(h in BOX and weight(h) == V for h in QUADRICS)
    assert sum(QUADRICS.values()) == -1
    center, outer = Counter(), Counter()
    for I in SPLITS:
        sides = blocks(I)

        def rows(h):
            if not freq(h, I):
                v = [(1, 0)] + [ROOTS[j*freq(h, K) % 6] for K in sides for j in range(1, 6)]
                yield 1, tuple(2*a+b for a, b in v)
                yield 3, tuple(b for a, b in v)

        center[verify(rows, 1+5*len(sides), QUADRICS)] += 1
        for P, Q in paired(I, sides):
            i, = set(I) & set(P)
            g = (Cut(I, i, tuple(sorted(set(P)-{i})), P, Q),)
            for k in (1, 2, 3):
                outer[verify(lambda h: leaf_rows(h, g, k), 2, QUADRICS, EVEN)] += 1
    assert sum(center.values()) == 25 and sum(outer.values()) == 585
    print("Full quadrics through a line, 25 central and 585 outer matrices.")


def grids():
    gaps = Counter()
    for I in SPLITS:
        J = complement(I)
        for e, f in product(shifts(I), shifts(J)):
            def value(h):
                if freq(h, I):
                    return 0
                return norm(restrict(h, I), e)*norm(restrict(h, J), f)

            if not any(map(value, EVEN)):
                gaps[sum(n*value(h) for h, n in COEFF.items())] += 1
                assert sum(n*value(h) for h, n in QUADRICS.items()) >= 0
    assert gaps == {0: 648, 4: 4, 16: 44, 48: 4}
    print("Grid gaps", sorted(gaps.items()))


def counterexample():
    """Twelve quadric lines and two pairs of translates, computed separately."""
    I, R, P, M = map(label, ("023", "123", "13", "03"))
    data, groups = prepare(I, split(R))
    g, = [g for g in groups if g[0].P == P]
    assert (g[1].center, g[1].P) == (R, M)
    _, _, _, _, left, right = data
    central = [1]*12+[0]*12+[2*int(S == P) for S in left]+[2*int(S == M) for S in right]

    def value(h):
        x, y = freq(h, I), freq(h, R)
        p = int(freq(h, P) == 0 and x % 2 == 0)
        q = int(freq(h, M) == 0 and y % 2 == 0)
        d = 4*((p-q)**2 if x == y else p+q)
        square = sum(f*sum(a*b for a, b in zip(row, central))**2
                     for f, row in central_rows(h, data))
        extra = sum((2*row[0]+2*row[2])**2 for _, row in leaf_rows(h, g, 2))
        assert square+4*extra == 4*d
        return d

    for h in BOX:
        d = value(h)
        if weight(h) in (OMEGA, CONJ):
            assert d == 0
    assert {h: value(h) for h in SIGNAL if value(h)} == {
        label("023223"): 4, label("410001"): 4}
    assert sum(n*value(h) for h, n in SIGNAL.items()) == -8
    assert sum(n*value(h) for h, n in COEFF.items()) == 4
    print("The 16 lines kill both even sectors. Old gap -8, new gap 4.")


def run():
    assert len(PAIRS) == 195 and (len(EVEN), len(MIDDLE)) == (67, 120)
    assert all(h in BOX and weight(h) == V for h in COEFF)
    assert len(COEFF) == 13 and sum(COEFF.values()) == -1
    chains()
    counterexample()
    central, outer = Counter(), Counter()
    for A, Z in PAIRS:
        data, groups = prepare(A, Z)
        width = 24+len(data[-2])+len(data[-1])
        central[verify(lambda h: central_rows(h, data), width)] += 1
        for g in groups:
            for k in (1, 2, 3):
                outer[verify(lambda h: leaf_rows(h, g, k), 2*len(g))] += 1
    for name, counts, expected in (("Central", central, {0: 164, 1: 10, 2: 13, 4: 8}),
                                   ("Outer", outer, {0: 4624, 1: 200, 2: 36})):
        ranks = Counter()
        for (_, rank), count in counts.items():
            ranks[rank] += count
        assert ranks == expected
        print(name, sum(ranks.values()), "matrices by rank", sorted(ranks.items()))
    assert sum(central.values()) == 195 and sum(outer.values()) == 4860
    quadrics()
    grids()


if __name__ == "__main__":
    run()
