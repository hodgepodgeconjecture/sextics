"""Third-order test for the normalization. See cyclic-nodal-twist.md.

Variable t runs along the binary line. Polynomials have increasing t-degree.
Series in the deformation parameter have four terms, indexed from zero.
"""
from math import comb

import numpy as np
import sympy as sp

from cyclic_nodal_twist import (CHARS, DEGS, PRIME, SEED, T, add, echelon, model,
                                monomials, rank, u, w)

p = PRIME
P, Q = np.array(SEED[:3]), np.array(SEED[3:6])
c = SEED[6]
ci = pow(c, -1, p)
j, k = 12, 9
assert (j*j+1) % p == (7*k-5) % p == 0


def tangent(G):
    """Pull the normal equations back to the plane curve. Here w denotes r."""
    A, B = (sum(int(t)*u**(2-i)*T**i for i, t in enumerate(F)) for F in [P, Q])
    ell = c*(A**3 + j*B**3)
    psi = [w*u, 0, w*T, A, B, w**2]

    def pullback(F):
        return sum(int(t)*sp.prod(a**i for a, i in zip(psi, m)) for m, t in F.items())

    def triples(d):
        return [m for m in monomials(d, 3) if m[2] < 6]

    g = [pullback(F) for F in G[4:]]
    cols = [(i, m) for i, t in enumerate(DEGS[:4]) for m in triples(2*t)]
    rows = triples(12)
    M = np.zeros((len(rows)+6, len(cols)), dtype=np.int64)
    for col, (i, (s, t, r)) in enumerate(cols):
        exp = u**s*T**t*w**r
        reduced = sp.rem(g[i]*exp, w**6+ell, w)
        for m, a in sp.Poly(reduced, u, T, w, modulus=p).terms():
            M[rows.index(m), col] = int(a) % p
        if r == 0 and i in (1, 2):
            # At r=0 the two quadric variations must be proportional to (P,Q).
            res = sp.rem((B if i == 1 else -A)*exp, ell, T,
                         domain=sp.GF(p).poly_ring(u))
            for (_, degree), a in sp.Poly(res, u, T, modulus=p).terms():
                M[len(rows)+degree, col] = int(a) % p
    assert M.shape == (69, 63) and (rank(M[:-6]), rank(M)) == (54, 60)
    shifts = []
    for h in range(6):
        ix = [i for i, (slot, (_, _, r)) in enumerate(cols)
              if (5*r-CHARS[slot]-3*DEGS[slot]) % 6 == h]
        shifts.append(len(ix)-rank(M[:, ix]))
    assert shifts == [0, 3, 0, 0, 0, 0]
    print("On the normalization all three tangent directions have shift one.")


def add_poly(*args):
    out = np.zeros(max(map(len, args)), dtype=np.int64)
    for a in args:
        out[:len(a)] += a
    return out % p


def mul(*args):
    r = [1]
    for a in args:
        r = np.convolve(r, a) % p
    return r


def constant(t):
    return [np.array([t], dtype=np.int64)] + [np.zeros(1, dtype=np.int64) for _ in range(3)]


def times(*args):
    r = constant(1)
    for a in args:
        r = [add_poly(*(mul(r[i], a[n-i]) for i in range(n+1))) for n in range(4)]
    return r


def plus(*args):
    return [add_poly(*cs) for cs in zip(*args)]


def scale(t, r):
    return [t*x % p for x in r]


def pad(l, n):
    assert len(l) <= n
    return np.array(list(l)+[0]*(n-len(l)), dtype=np.int64)


def parts(d, A):
    # V_d, X_d, Y_d, H_d in the affine chart w=1.
    return np.split(A, [d, 2*d+3, 3*d+6])


def system(C):
    V, X, Y, H = map(list, zip(*[parts(i+1, v) for i, v in enumerate(C)]))
    V = [np.array([0])] + V
    X, Y, H = [P] + X, [Q] + Y, [np.array([0])] + H
    N = plus(constant(1), scale(-1, H))
    T3 = constant(0)
    T3[0] = np.array([0, 0, 0, 1])
    L = scale(c, plus(times(X, X, X), scale(j, times(Y, Y, Y))))
    M = scale(ci, plus(times(X, X, X), scale(-j, times(Y, Y, Y))))
    F = plus(constant(1), times(T3, T3), scale(k, T3),
             scale(k, plus(times(X, Y), times(T3, Y),
                           times(V, plus(times(plus(constant(1), T3), X, Y), times(Y, Y, Y))))))
    return plus(times(F, N), scale(-1, L), scale(-1, times(M, N, N)))


# At the six branches all operations take place modulo ell(t).
ell = add_poly(mul(P, P, P), j*mul(Q, Q, Q))


def rem(t):
    z = pad(t, max(len(t), 6))
    r = pow(int(ell[6]), -1, p)
    for i in range(len(t)-1, 5, -1):
        z[i-6:i+1] = (z[i-6:i+1]-int(z[i])*r*ell) % p
    return z[:6] % p


def pr(*args):
    return rem(mul(*args))


def inv(y):
    A = np.column_stack([pr(t, y) for t in np.eye(6, dtype=np.int64)])
    r, pi = echelon(np.column_stack([A, [1, 0, 0, 0, 0, 0]]), True, p)
    assert pi == list(range(6))
    return r[:, -1]


def der(v):
    return np.array([i*x for i, x in enumerate(v) if i], dtype=np.int64)


E0 = inv(P)
ratio = pr(Q, E0)
D1 = rem(der(P))
J = inv(rem(der(Q))-pr(ratio, D1))


def ev(A, r):
    """Coefficients of A(t+r*delta) through order two in delta."""
    return [pr(np.array([comb(i, n)*int(a) for i, a in enumerate(A) if i >= n] or [0]),
               *([r]*n)) for n in range(3)]


def edge(C, d):
    # For q=u on x=1 put delta=epsilon/q. At the boundary T/q has
    # degree <=1 in delta and w/q^2 has degree <=2.
    (_, P1, Q1, _), (_, P2, Q2, _), (_, P3, Q3, _) = [
        parts(i+1, a) for i, a in enumerate(C)]
    t1 = -pr(J, E0, rem(Q1)-pr(ratio, P1)) % p
    d1 = (pr(D1, t1)+pr(P1, E0)) % p
    e1 = -pr(E0, E0, d1) % p

    def step(A, A1, A2):
        return (ev(A, t1)[2]+pr(A1, e1)+pr(ev(A1, t1)[1], E0)+pr(A2, E0, E0)) % p

    d2 = step(P, P1, P2)
    s = step(Q, Q1, Q2)-pr(ratio, d2)
    if d == 2:
        return s % p
    e2 = -pr(E0, pr(e1, d1)+pr(E0, d2)) % p

    def step3(A1, A2, A3):
        z = ev(A1, t1)
        return (pr(A1, e2)+pr(z[1], e1)+pr(z[2], E0)+2*pr(A2, E0, e1)
                +pr(ev(A2, t1)[1], E0, E0)+pr(A3, E0, E0, E0)) % p

    return np.r_[step3(P1, P2, P3), step3(Q1, Q2, Q3)]


def equations(C, d):
    v = np.trim_zeros(system(C)[d], 'b')
    return np.r_[pad(v, d+7), edge(C, d) if d >= 2 else np.zeros(0, dtype=np.int64)]


def empty():
    return [np.zeros(4*d+7, dtype=np.int64) for d in range(1, 4)]


def block(d):
    A = empty()
    L = []
    for v in np.eye(4*d+7, dtype=np.int64):
        A[d-1] = v
        L.append(equations(A, d))
    M = np.array(L).T
    l, n = M.shape
    R, pi = echelon(np.column_stack([M, np.eye(l, dtype=np.int64)]), True, p)
    piv = [i for i in pi if i < n]
    free = [i for i in range(n) if i not in piv]
    Z = np.eye(n, dtype=np.int64)[free]
    Z[:, piv] = -R[:len(piv), free].T % p
    assert (l, n, len(piv)) == [(8, 11, 8), (15, 15, 15), (22, 19, 19)][d-1]
    return R[:, n:], Z


def main():
    tangent(model())
    assert not np.any(system(empty())[0] % p)
    _, Z1 = block(1)
    S2, _ = block(2)
    S3, _ = block(3)

    def cubic(t):
        A = empty()
        A[0] = np.array(t) @ Z1 % p
        assert not np.any(equations(A, 1))
        A[1] = -S2 @ equations(A, 2) % p
        assert not np.any(equations(A, 2))
        return (S3 @ equations(A, 3) % p)[19:]

    # Interpolate the homogeneous cubic obstructions at ten directions.
    B = list(monomials(3, 3))
    E = np.array([[int(np.prod([x**n for x, n in zip(t, m)])) for m in B]
                  for t in B], dtype=np.int64)
    values = np.array([cubic(t) for t in B])
    R, pi = echelon(np.column_stack([E, values]), True, p)
    assert pi == list(range(10))
    forms = R[:, 10:].T
    for d in range(4, 8):
        T = list(monomials(d, 3))
        A = []
        for f in forms:
            for m in monomials(d-3, 3):
                v = np.zeros(len(T), dtype=np.int64)
                for n, coeff in zip(B, f):
                    v[T.index(add(m, n))] = coeff
                A.append(v)
        assert rank(A) == [9, 18, 27, 36][d-4]
    print("Ranks 8, 15, 19. The cubic obstructions span all 36 septics by multiplication.")


if __name__ == '__main__':
    main()
