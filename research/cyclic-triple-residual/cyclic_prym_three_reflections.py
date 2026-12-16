"""Exact local tests for four quadrics on the Fermat sextic.

OpenAI Codex assistance. Requires python-flint, NumPy and the fixed polynomial reader.
"""

from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np
from flint import nmod_mat, nmod_poly

from small_denominator_bound import polynomial


P = 43
HALF = (P + 1) // 2
A0 = (24, 37, 16)
B0 = (6, 26, 29)
C0 = (40, 35, 8)
L0 = (2, 3)


def matrix(rows):
    return nmod_mat((np.array(rows, dtype=np.int64) % P).tolist(), P)


def kernel(rows):
    m, dim = matrix(rows).nullspace()
    return np.array(m.tolist(), dtype=np.int64)[:, :dim].T


def binary_checks():
    a, b, c, l = [nmod_poly(list(row), P) for row in [A0, B0, C0, L0]]
    z = nmod_poly([0, 1], P)
    assert not a**3 + b**3 + c**3 - 3*a*c*l**2 + 1 + z**6
    branch = a * b * (c**2 - 4*a*l**2)
    assert branch.degree() == 8
    assert branch.gcd(branch.derivative()).degree() == 0
    j = [a**2 - c*l**2, b**2, c**2 - a*l**2]
    assert j[0].degree() == j[1].degree() == 4
    assert j[0].gcd(j[1]).degree() == 0

    def coeffs(f, d):
        return [int(f[i]) for i in range(d + 1)]

    u = [coeffs(f * z**k, 5) for f in j for k in range(2)]
    v = [coeffs(f, 4) for f in j + [c*l, c*l*z]]
    determinants = (int(matrix(u).det()), int(matrix(v).det()))
    print("binary determinants", determinants)
    w = [coeffs(f * z**k, 6) for f in j[:2] for k in range(3)]
    socle = kernel(w)
    assert socle.shape == (1, 7)
    return socle[0]


# The monomial (i,j,m) means y^i w^j times the squarefree product
# selected by the four bits of m, in order u,T,r=v+x,s=v-x.
def binary(a):
    return {(len(a) - 1 - i, i, 0): v for i, v in enumerate(a) if v}


def plus(*args):
    ans = {}
    for f in args:
        for h, c in f.items():
            ans[h] = (ans.get(h, 0) + int(c)) % P
    return {h: c for h, c in ans.items() if c}


def scale(c, a):
    return {h: int(c) * v % P for h, v in a.items() if int(c) * v % P}


def shift(a, i=0, j=0, mask=0):
    return {(k+i, n+j, m ^ mask): v for (k, n, m), v in a.items()}


a, b, c, l = map(binary, (A0, B0, C0, L0))
y, w = {(1, 0, 0): 1}, {(0, 1, 0): 1}
u, T, r, s = [{(0, 0, 1 << i): 1} for i in range(4)]
v = scale(HALF, plus(r, s))
x = scale(HALF, plus(r, scale(-1, s)))
SQUARES = [a, b, plus(c, scale(2, shift(l, mask=1))),
           plus(c, scale(-2, shift(l, mask=1)))]


@lru_cache(None)
def monomial_product(h, k):
    i, j, m = h
    p, q, n = k
    if i or j or p or q:
        return shift(monomial_product((0, 0, m), (0, 0, n)), i+p, j+q)
    if not m & n:
        return {(0, 0, m | n): 1}
    bit = (m & n).bit_length() - 1
    h0 = monomial_product((0, 0, m ^ (1 << bit)), (0, 0, n ^ (1 << bit)))
    return times(h0, SQUARES[bit])


def times(*args):
    result = {(0, 0, 0): 1}
    for f in args:
        result = plus(*(scale(v0 * v1, monomial_product(h, k))
                        for h, v0 in result.items() for k, v1 in f.items()))
    return result


def terms(*items):
    return plus(*(scale(n, times(*factors)) for n, *factors in items))


@lru_cache(None)
def basis(d):
    return [(d-m.bit_count()-j, j, m)
            for m in range(16) for j in range(d-m.bit_count()+1)]


def vector(f, d=6):
    assert set(f).issubset(set(basis(d)))
    return np.array([f.get(h, 0) for h in basis(d)], dtype=np.int64)


def columns(z):
    return [{h: int(v) for h, v in zip(basis(2), row) if v}
            for row in z.reshape(4, -1)]


def linear():
    gradients = [terms((3, a, a), (-3, c, l, l)), scale(3, times(b, b)),
                 terms((3, c, c), (-3, a, l, l)), scale(-6, times(c, u, l))]
    actions = [vector(times(g, {h: 1})) for g in gradients for h in basis(2)]
    target = terms((1, u, T, a, b), (1, u, y, w, T, b), (1, u, l, y, T, b),
                   (1, a, a, l, y), (1, a, x, y, w, w), (1, u, v, y, y, y, w))
    original = terms((1, u, u, u, T, T, T), (1, u, y, w, T, T, T),
                     (1, v, x, y, T, T, T), (1, u, u, u, v, x, y),
                     (1, u, u, x, y, w, w), (1, u, v, y, y, y, w))
    assert target == original
    return np.array(actions), vector(target)


def solve(m, rhs):
    reduced, rank = matrix(np.column_stack((m.T, rhs))).rref()
    e = np.array(reduced.tolist(), dtype=np.int64)[:rank]
    sol = np.zeros(len(m), dtype=np.int64)
    piv = np.argmax(e != 0, axis=1)
    assert max(piv) < len(sol)
    sol[piv] = e[:, -1]
    assert not ((sol @ m - rhs) % P).any()
    return sol


def quadratic(z, h):
    d, e, g, k = columns(z)
    ku = shift({m: v for m, v in k.items() if m[2] & 1}, mask=1)
    return vector(terms(
        (3, a, d, d), (3, b, e, e), (3, c, g, g),
        (-3, d, g, l, l), (-6, g, u, l, k), (-3, c, k, k),
        (-6, c, l, d, ku),
        (-h, u, T, d, b), (-h, u, T, a, e), (-h, u, y, w, T, e),
        (-h, u, l, y, T, e), (-h, k, y, T, b), (-2*h, a, d, l, y),
        (-h, u, a, k, y), (-h, d, x, y, w, w)))


def verify_displacement(z, h, expected):
    # Independent reduction in the four perturbed quadrics modulo epsilon^3.
    # Keys give exponents of y,w,u,T,r,s. Repeatedly replace one square.
    d, e, g, k = columns(z)
    velocity = (d, e, plus(g, scale(2, k)), plus(g, scale(-2, k)))
    axes = [(0, 0, 1 << j) for j in range(4)]

    def unpack(key):
        return key[:2] + tuple(int(bool(key[2] & a[2])) for a in axes)

    def product(powers, factors, remaining):
        return plus(*(scale(coeff, reduce_key(tuple(a+b for a, b in zip(powers, unpack(m))),
                                             remaining))
                      for m, coeff in factors.items()))

    @lru_cache(None)
    def reduce_key(key, remaining):
        if remaining < 0:
            return {}
        for j in range(4):
            if key[2+j] >= 2:
                rest = list(key)
                rest[2+j] -= 2
                return plus(product(rest, SQUARES[j], remaining),
                            product(rest, velocity[j], remaining-1))
        mask = sum(bit << j for j, bit in enumerate(key[2:]))
        return {(key[0], key[1], mask): 1} if remaining == 0 else {}

    for order in range(3):
        vals = []
        for term, coeff in polynomial.items():
            mult = {7: 1, 5: -h}[coeff]
            left = order - (coeff == 5)
            # Use v=(r+s)/2 and x=(r-s)/2 before reducing.
            du, dv, dt, dx, dy, dw = term
            for i in range(dv+1):
                for j in range(dx+1):
                    c0 = mult * comb(dv, i)*comb(dx, j)*(-1)**j*pow(HALF, dv+dx, P)
                    vals.append(scale(c0, reduce_key((dy, dw, du, dt, dv+dx-i-j, i+j), left)))
        computed = vector(plus(*vals))
        assert np.array_equal(computed, expected if order == 2 else np.zeros_like(computed))
    reduce_key.cache_clear()


def tangent(m, target):
    size = len(basis(2))
    dims = []
    for ch in (0, 2, 4, 8, 6, 10, 12, 14):
        ii = [i for i, (_, _, r0) in enumerate(basis(2)) if r0 & 14 == ch]
        jj = [i for i, (_, _, r0) in enumerate(basis(6)) if r0 & 14 == ch]
        ix = [i + k*size for k in range(4) for i in ii]
        rank = matrix(m[np.ix_(ix, jj)]).rank() if ix else 0
        dims.append((len(ix), len(jj), rank))
    print("source, target, rank by character", dims)
    assert dims == [(20, 13, 13)] + [(12, 11, 11)]*3 + [(4, 9, 4)]*3 + [(0, 7, 0)]
    assert m.shape == (68, 80)
    assert matrix(m).rank() == 58
    assert matrix(np.vstack((m, target))).rank() == 58
    assert matrix(np.vstack((m, vector(times(T, w, w, w, v, v))))).rank() == 59
    # Prescribe the coefficients of uT, ur, us in the fourth displacement.
    free = [3*size + basis(2).index((0, 0, i)) for i in (3, 5, 9)]
    idx = [i for i in range(4*size) if i not in free]

    def lift(h, slot=None):
        z = np.zeros(4*size, dtype=np.int64)
        if slot is not None:
            z[free[slot]] = 1
        z[idx] = solve(m[idx], (h*target - z @ m) % P)
        assert not ((z @ m - h*target) % P).any()
        if slot is not None:
            assert all(not v or key[2] & 14 == (2 << slot)
                       for f in columns(z) for key, v in f.items())
        return z

    return lift(1), [lift(0, slot) for slot in range(3)]


def obstruction(m, velocity, tangent_vectors):
    ranks = []
    for i, j in combinations(range(3), 2):
        pair = (2 << i) + (2 << j)
        jj = [k for k, (_, _, mask) in enumerate(basis(6)) if mask & 14 == pair]
        projection = kernel(m[:, jj])
        assert projection.shape == (5, 9)

        def value(z, h):
            return projection @ quadratic(z, h)[jj] % P

        g, k = tangent_vectors[i], tangent_vectors[j]
        both = value(velocity, 1)
        coeff = np.array([both, value(velocity + g, 1) - both,
                          value(velocity + k, 1) - both, value(g + k, 0)]) % P
        ranks.append((matrix(coeff).rank(), matrix(coeff[3:]).rank()))
    print("pair ranks and central ranks", ranks)
    assert ranks == [(4, 1), (4, 1), (3, 1)]


def cylinder(m, socle):
    size = len(basis(2))
    ix = [i+k*size for k in range(4) for i, (_, _, mask) in enumerate(basis(2))
          if mask & 14 == 0]
    motions = []
    for row in kernel(m[ix].T):
        z = np.zeros(4*size, dtype=np.int64)
        z[ix] = row
        motions.append(columns(z))
    assert len(motions) == 7
    traces = []
    for binary_factor in (times(y, b), times(w, w, w), times(y, y, y), times(y, c)):
        cup = np.zeros((7, 7), dtype=np.int64)
        for i, j in combinations(range(7), 2):
            g, k = motions[i], motions[j]
            d = terms((1, binary_factor, g[2], k[3]),
                      (-1, binary_factor, g[3], k[2]))
            h = sum(socle[t] * d.get((6-t, t, 1), 0) for t in range(7))
            cup[i, j], cup[j, i] = h % P, -h % P
        traces.append(cup)
    ranks = [matrix(z).rank() for z in traces]
    joint = matrix([z.flatten() for z in traces]).rank()
    print("cylinder ranks and span", ranks, joint)
    assert ranks == [6]*4 and joint == 4


if __name__ == '__main__':
    functional = binary_checks()
    actions, source = linear()
    velocity, directions = tangent(actions, source)
    probes = [(velocity, 1)] + [(velocity+z, 1) for z in directions]
    probes += [(g+k, 0) for g, k in combinations(directions, 2)]
    for z, h in probes:
        verify_displacement(z, h, quadratic(z, h))
    print("Direct quadratic checks", len(probes))
    obstruction(actions, velocity, directions)
    cylinder(actions, functional)
