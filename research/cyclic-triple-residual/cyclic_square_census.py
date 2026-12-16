"""Finite-field census for the divided genus-73 equations at r=0.

Binary coefficient lists are in increasing T-degree. For speed filter Q by
testing its values on the whole projective line using integer bit sets.
Every surviving discriminant is then tested as a polynomial.
"""
from itertools import product

import numpy as np

import cyclic_complete_intersection as ci
import cyclic_complete_smoothing as smoothing
from small_denominator_bound import add, echelon, polynomial

# All normalized squares, after removing the deck locus, first lifts, second lifts.
COUNTS = {
    11: (239, 211, 1, 0), 13: (645, 645, 0, 0), 17: (1128, 1023, 10, 1),
    19: (1404, 1332, 21, 0), 23: (2968, 2747, 5, 0), 29: (6412, 6412, 10, 0),
    31: (7092, 7092, 12, 0),
}


def binary_product(x, y):
    a = [0]*(len(x)+len(y)-1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            a[i+j] += u*v
    return tuple(b % ci.P for b in a)


def lin(*pairs):
    return tuple(sum(c*v[j] for c, v in pairs) % ci.P for j in range(len(pairs[0][1])))


def square_root(f, roots):
    i = next((i for i, c in enumerate(f) if c), None)
    if i is None or i % 2 or f[i] not in roots:
        return None
    k = i//2
    h = [0]*4
    h[k] = roots[f[i]]
    inv = pow(2*h[k], -1, ci.P)
    for j in range(k+1, 4):
        h[j] = (f[k+j]-sum(h[a]*h[k+j-a] for a in range(k+1, j)))*inv % ci.P
    return h if binary_product(h, h) == f else None


def seeds():
    p = ci.P
    t = 5*pow(7, -1, p) % p
    roots = {x*x % p: x for x in range(p)}
    points = [(1, i) for i in range(p)] + [(0, 1)]
    quads = list(product(range(p), repeat=3))
    q0, q1, q2 = np.array(quads, dtype=np.int64).T
    masks = {}
    for v, z in points:
        value = (v*v*q0+v*z*q1+z*z*q2) % p
        masks[v, z] = [int.from_bytes(np.packbits(value == a, bitorder='little').tobytes(),
                                      'little') for a in range(p)]
    V, Z3 = (1, 0), (0, 0, 0, 1)
    diag = (1, 0, 0, 0, 0, 0, 1)
    mul = binary_product
    for lam in range(2, p-1):
        mu = pow(lam, -1, p)
        if lam >= mu:
            continue
        c = t*pow(mu-lam, -1, p) % p
        allowed = {}
        for v, z in points:
            for l in range(p):
                bits = 0
                for q in range(p):
                    r = t*((v+l)*q+z**3)+l**3+c*c*v*v*l
                    a = v**6+z**6+t*v*z**3*q-(lam+mu)*q**3
                    if (r*r-4*a) % p in roots:
                        bits |= masks[v, z][q]
                allowed[v, z, l] = bits
        for ell in product(range(p), repeat=2):
            if not any(ell):
                continue
            bits = -2  # omit the zero quadric, index zero
            for v, z in points:
                bits &= allowed[v, z, (v*ell[0]+z*ell[1]) % p]
                if not bits:
                    break
            while bits:
                i = (bits & -bits).bit_length()-1
                bits &= bits-1
                q = quads[i]
                r = lin((t, mul(lin((1, V), (1, ell)), q)), (t, Z3),
                        (1, mul(mul(ell, ell), ell)), (c*c, mul(mul(V, V), ell)))
                a = lin((1, diag), (t, mul(mul(V, Z3), q)), (-lam-mu, mul(mul(q, q), q)))
                h = square_root(lin((1, mul(r, r)), (-4, a)), roots)
                if h is not None:
                    half = pow(2, -1, p)
                    yield q, ell, lin((half, r), (half, h)), lin((half, r), (-half, h)), lam, mu, c


def factors(q, ell, a, b, lam, mu, c):
    p = ci.P
    t = 5*pow(7, -1, p) % p

    def shift(v, key, scale=1):
        return {add(tuple(map(int, key)), (0, len(v)-1-j, j, 0, 0, 0)): y*scale % p
                for j, y in enumerate(v) if y*scale % p}

    f = ci.form
    f0 = f(z000110=1) | shift(q, '000000', -1)
    f1 = f(z000002=1) | shift(ell, '100000', -1)
    f2 = f(z300000=1) | shift(a, '000000')
    g2 = f(z300000=1) | shift(b, '000000')
    f3 = f(z000300=1, z000030=lam, z110001=c)
    g3 = f(z000300=1, z000030=mu, z110001=-c)
    quartic = lin((-lam-mu, binary_product(q, q)), (t, (0, 0, 0, 1, 0)))
    g0 = (f(z000220=-lam-mu, z310000=t, z200002=t)
          | shift(q, '000110', -lam-mu) | shift(quartic, '000000'))
    quad = lin((1, binary_product(ell, ell)), (t, q), (c*c, (1, 0, 0)))
    g1 = f(z000004=1) | shift(ell, '100002') | shift(quad, '200000')
    return f0, f1, f2, f3, g0, g1, g2, g3


def first_lift(f):
    rows, cols, m = ci.block(f, ci.EXTRA)
    rhs = ci.vector(rows, {ci.E: 1})
    reduced, piv = echelon(np.column_stack([m, rhs]), True, ci.P)
    if m.shape[1] in piv:
        return None
    assert ci.koszul_ranks(f, ci.EXTRA, cols, m) == (25, 3)
    v = np.zeros(len(cols), dtype=np.int64)
    v[piv] = reduced[:len(piv), -1]
    assert np.array_equal(m @ v % ci.P, rhs)
    return ci.unpack(cols, v)


def census(p):
    ci.P = p
    target = {m: k*pow(7, -1, p) % p for m, k in polynomial.items() if m != ci.E}
    total = tested = first = second = 0
    for data in seeds():
        total += 1
        q, ell = data[:2]
        if not (q[1] or q[2] or ell[1]):
            continue
        tested += 1
        f = factors(*data)
        assert ci.phi(f) == target
        v = first_lift(f)
        if v is None:
            continue
        first += 1
        rows, cols, m = ci.block(f, ci.DELTA)
        assert ci.koszul_ranks(f, ci.DELTA, cols, m) == (25, 3)
        rhs = -ci.vector(rows, ci.phi(v)) % p
        if ci.rank(np.column_stack([m, rhs])) == 25:
            second += 1
            assert p == smoothing.P
            old = smoothing.seed()
            assert f == old or f == tuple(old[i ^ 4] if i in (2, 6) else old[i] for i in range(8))
            smoothing.check_smoothing(old)
            smoothing.check_tangents(old)
    assert (total, tested, first, second) == COUNTS[p]
    print('p, square, tested, first, second:', p, total, tested, first, second, flush=True)


if __name__ == '__main__':
    original = ci.P
    try:
        for prime in COUNTS:
            census(prime)
    finally:
        ci.P = original
