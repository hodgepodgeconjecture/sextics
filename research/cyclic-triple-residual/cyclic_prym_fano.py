"""Line incidence and the two-pole trace on its conics.

This replay checks the input, the two finite seeds, the conic determinants
and residue sums, and the algebra of the elliptic transfer. The geometric
argument is in the accompanying note. Prepared with OpenAI Codex assistance.
"""

from math import prod

import sympy as sp

from small_denominator_bound import polynomial, source


def data():
    diagonal = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    S = {a: 1 for a in polynomial if max(a) < 6}
    assert polynomial == {**diagonal, **{a: 5 for a in S}}
    assert len(S) == 6 and source == (3, 0, 0, 3, 0, 0)
    L = [a[:2]+a[3:] for a in S if a[2] == 3]
    assert len(L) == 3
    return L


def transfer():
    a, L, q, T = sp.symbols("a L q T")
    M = q**3-a*L**2
    B = M-L**2/4
    F = T**6+L*T**3+M
    FT = F.diff(T)
    d2 = 1+4*a
    # (x,y)=(lambda q/T^2, (2a L/T^3-1)/d)
    assert sp.expand((2*a*L-T**3)**2-d2*T**6-4*a*q**3+4*a*F) == 0
    assert sp.expand(FT-3*T**2*(2*T**3+L)) == 0
    # Along F=0 with the line and a fixed, x' is taken in local T.
    # The t' term is O(F_T). The normalized T dx/(y F_T)
    # residues omit q and lambda/d.
    h = sp.cancel((-2*d2/(2*a*L-T**3))*T/FT)
    term0 = sp.residue(h, T, 0)
    assert sp.cancel(term0+d2/(3*a*L**2)) == 0
    term1 = sp.cancel(sp.cancel(h*(2*T**3+L)/(6*T**2)).subs(L, -2*T**3))
    assert sp.cancel(term1-(4/(9*L**2)).subs(L, -2*T**3)) == 0
    assert sp.cancel(term0+4/(3*L**2)+1/(3*a*L**2)) == 0
    assert sp.cancel(1/(L**2*B)-1/(L**2*M)-1/(4*B*M)) == 0
    assert sp.cancel(q/(L**2*M)-1/(L**2*q**2)-a/(q**2*M)) == 0
    print("Elliptic map, both ramification residues and pole exchanges OK")


def seed(L, p, slopes, scales):
    t = sp.Symbol("t")

    def mod(f):
        return sp.Poly(f, t, modulus=p).as_expr()

    def column(f, n):
        return sp.Matrix([int(f.expand().coeff(t, i)) % p for i in range(n)])

    tau = next(i for i in range(1, p) if pow(i, 3, p) == 20)
    q = tau*t
    h = sp.Matrix([c*(1+j*t) for c, j in zip(scales, slopes)])
    u, v, x, y, w = h
    ell = mod(sum(prod(b**e for b, e in zip(h, m)) for m in L))
    assert mod(ell-(u**3+u*y*w+v*x*y)) == 0
    assert ell.coeff(t, 0) and ell.coeff(t, 3)
    G = mod(v**2*w**3)
    assert mod(sum(a**6 for a in h)-q**3) == 0
    assert len(set(slopes)) == 5

    # Hold q fixed. Vary the five intercepts, then the five slopes.
    J = sp.Matrix.hstack(*(column(6*a**5*b, 7) for b in (1, t) for a in h))
    minor = int(J[:, :7].det()) % p
    assert minor
    inv = J[:, :7].inv_mod(p)

    def vector(rhs, free):
        z = (-inv*(rhs+J[:, 7:]*free)).col_join(free)
        z = z.applyfunc(lambda a: int(a) % p)
        assert all(int(a) % p == 0 for a in J*z+rhs)
        return z[:5, :]+t*z[5:, :]

    f, g = (vector(sp.zeros(7, 1), sp.eye(3)[:, i]) for i in (0, 1))
    j = vector(column(ell**2, 7), sp.zeros(3, 1))
    D = mod(sp.Matrix.hstack(h, h.diff(t), f, g, j).det(method="domain-ge"))
    assert D and sp.degree(D, t) <= 3

    # Sum residues at the zeros 0, infinity of q=tau*t.
    # At infinity replace every degree-n form H by t^n H(1/t).
    def reverse(H, n):
        return mod(t**n*H.subs(t, 1/t))

    def linear(N, L0):
        denom = (q/t)**2*L0**2
        a, b = map(int, column(N, 2))
        c, d = map(int, column(denom, 2))
        return ((b*c-a*d)*pow(c, -2, p)) % p

    numerator = mod(G*D)
    r0 = linear(numerator, ell)
    rinf = -linear(reverse(numerator, 8), reverse(ell, 3)) % p
    total = (r0+rinf) % p
    assert total
    print("Modulo", p, "tau", tau, "minor", minor, "D", D)
    print("Residues", r0, rinf, "sum", total)
    return minor, r0, rinf, total


def fixed_seed(p, a, tau, h0, h1):
    k = 5*pow(7, -1, p) % p
    assert k and a*(4*a+1)*h1[-1] % p
    t = sp.Symbol("t")
    coords = sp.symbols("u v x y w")
    u, v, x, y, w = coords
    M = sum(s**6 for s in coords)+k*(u**3*v*x*y+u**2*x*y*w**2+u*v*y**3*w)
    L = k*(u**3+u*y*w+v*x*y)
    q = tau*t
    h = sp.Matrix(h0)+t*sp.Matrix(h1)
    param = dict(zip(coords, h))

    def poly(f):
        return sp.Poly(f.subs(param), t, modulus=p)

    def col(f):
        P = poly(f)
        return sp.Matrix([int(P.nth(i)) for i in range(7)])

    ell = poly(L)
    assert ell.TC() and ell.degree() == 3
    for f in M, M-pow(4, -1, p)*L**2:
        assert poly(f).degree() == 6 and poly(f).is_sqf

    F = M+a*L**2-q**3
    assert poly(F).is_zero
    J = sp.Matrix.hstack(*(col(b*F.diff(i)) for b in (1, t) for i in coords))
    det = int(J[:, :7].det()) % p
    assert det
    inv = J[:, :7].inv_mod(p)
    free = sp.diag(1, 1, 0)
    rhs = sp.zeros(7, 2).row_join(col(L**2))
    coeffs = (-inv*(rhs+J[:, 7:]*free)).col_join(free)
    assert all(int(c) % p == 0 for c in J*coeffs+rhs)
    lifts = coeffs[:5, :]+t*coeffs[5:, :]
    D = poly(sp.Matrix.hstack(h, h.diff(t), lifts).det(method="domain-ge"))
    assert not D.is_zero and D.degree() <= 3

    num, den = D*poly(v**2*w**3), tau**2*ell**2

    def endpoint(i, j, sign):
        n0, n1 = int(num.nth(i)), int(num.nth(i+sign))
        d0, d1 = int(den.nth(j)), int(den.nth(j+sign))
        return sign*(n1*d0-n0*d1)*pow(d0, -2, p) % p

    r0, rinf = endpoint(0, 0, 1), endpoint(8, 6, -1)
    total = (r0+rinf) % p
    print("Fixed member modulo", p, "minor", det, "D", D.as_expr())
    print("Residues", r0, rinf, "sum", total)
    assert total
    return det, r0, rinf, total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    transfer()
    labels = data()
    r = seed(labels, 59, (1, 2, 4, 14, 34), (3, 12, 28, 8, 3))
    s = seed(labels, 71, (1, 2, 4, 7, 31), (20, 3, 10, 9, 4))
    assert r == (6, 25, 57, 23)
    assert s == (45, 31, 32, 63)
    f = fixed_seed(11, 2, 4, (1, 1, 2, 9, 3), (1, 2, 7, 10, 1))
    assert f == (4, 8, 2, 10)
