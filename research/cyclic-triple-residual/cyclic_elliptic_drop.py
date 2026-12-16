"""Replay cyclic-elliptic-drop.md on the protected sextic.

The source uses a quartic double cover. Sections of the degree-six bundle
are binary cubics plus the square root times binary linears. We store them
in increasing powers of s in the chart t=1.
"""
from math import comb

import numpy as np
import sympy as sp

from small_denominator_bound import polynomial, source


def check_identity():
    assert source == (3, 0, 0, 3, 0, 0)
    u, q, v, a, b, c, e = sp.symbols("u q v a b c e")
    p, T, r = u+e*a, q-e*b, v+e*c
    coords = (u, v, T, sp.I*p, sp.I*q, -sp.I*r)
    pure, mixed = 0, 0
    for powers, coeff in polynomial.items():
        term = sp.prod(x**n for x, n in zip(coords, powers))
        if coeff == 7:
            pure += term
        else:
            assert coeff == 5
            mixed += term
    assert sp.expand(pure-(u**6-p**6+T**6-q**6+v**6-r**6)) == 0
    assert sp.expand(mixed-(u**3*T**3-u**3*v*p*q+u*q*r*(u*p*r-v*q**2)
                            +T**3*q*(u*r-v*p))) == 0
    G = u**3*q**3-u**4*v*q+u*q*(u**2-q**2)*v**2
    assert sp.expand(mixed.subs(e, 0)-G) == 0
    assert sp.expand(sp.cancel(pure/e).subs(e, 0)+6*(u**5*a+q**5*b+v**5*c)) == 0
    print("The paired plane and the exact divided equation agree with the record.")


def family():
    x, d, r = sp.symbols("x d r")
    h = sp.symbols("h0:5")
    H = sum(c*x**i for i, c in enumerate(h))
    a = d*r+sp.Rational(1, 2)+d*x/(r**2+1)
    a += (sp.Rational(1, 2)+d*r**3/(r**2+1))*x**2+d*x**3
    b = 1+r*x
    even = sp.expand((x**2-1)*(a**2+b**2*H)-x**4*a+x**4)
    odd = sp.expand((2*(x**2-1)*a-x**4)*b)
    assert all(sp.cancel(odd.coeff(x, i)) == 0 for i in (2, 3, 4))
    assert sp.cancel(even.coeff(x, 4).coeff(h[4])+1) == 0
    print("The free parameters are d, r and the first four quartic coefficients.")


def local_test():
    # At t=0 use u=z, q=c+a z+b z^2+... . Give e and z weight one.
    # Through total weight five the z^2,z^3,z^4 coefficients determining
    # c and a use the quartic alone. Here c=e^2 C and a=e L.
    z, e, A, B, L, D, b, v = sp.symbols("z e A B L D b v")
    u = z*e
    q = e**2*(D+L*z+b*z**2)
    p, T = u+e*A, q-e*B
    J = u**3*T**3-u**3*v*p*q+u*q*v**2*(u*p-q**2)-e*v*T**3*q*A
    H = (p**6-u**6+q**6-T**6).expand().coeff(e, 6)
    order5 = sp.expand(J).coeff(e, 5)-7*H
    expected = [A*D, D+A*L, L+A*b]
    for i, c in enumerate(expected, 2):
        assert sp.Poly(order5.coeff(z, i)-v**2*c, A, B, L, D, b, v, modulus=5).is_zero
    assert sp.expand(expected[0].subs(D, -A*L).subs(L, -A*b)) == b*A**3
    # The two other nonzero slopes use q as the parameter.
    for sign in (1, -1):
        u, q = sign*z+D, z
        Q4 = sp.expand(u*q*(u*(u+A)-q**2))
        assert sp.expand(Q4.coeff(z, 3)-2*D-A) == 0
        assert sp.expand(Q4.coeff(z, 2).subs(D, -A/2)+sign*A**2/4) == 0
    assert [comb(6,i) % 5 for i in range(1, 7)] == [1, 0, 0, 0, 1, 1]
    print("The local quartic gives b A^3 at infinity and the two square tests.")


def divided(z, h, m):
    """Return the 36 coefficients of 7F/5 modulo m, substituting before division."""
    modulus = 5*m
    u, q, v, A, B, C = z
    j = 2
    while (j*j+1) % modulus:
        j = (j-(j*j+1)*pow(2*j, -1, modulus)) % modulus
    coords = np.array([u, v, q-5*B, j*(u+5*A), j*q, -j*(v+5*C)]) % modulus
    coef = np.zeros((19, 7), dtype=np.int64)
    for powers, k in polynomial.items():
        term = np.zeros_like(coef)
        term[0, 0] = int(k)
        for row, n in zip(coords, powers):
            for _ in range(n):
                out = np.zeros_like(coef)
                for val, (a,b) in zip(row, [(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)]):
                    out[a:, b:] += term[:19-a, :7-b]*val
                term = out % modulus
        coef += term
    for i in range(6, 1, -1):
        coef[:, i-2] += np.convolve(coef[:, i] % modulus, h)[:19]
    c = np.r_[coef[:, 0], coef[:17, 1]] % modulus
    assert not np.any(c % 5)
    return c//5


def jacobian(z, h):
    base = divided(z, h, 25)
    cols = []
    for i in range(41):
        p, g = z.copy(), h.copy()
        if i < 36:
            p.flat[i] += 5
        else:
            g[i-36] += 5
        diff = (divided(p, g, 25)-base) % 25
        assert not np.any(diff % 5)
        cols.append(diff//5)
    return np.array(cols).T


def solve(M, rhs=None):
    n, m = M.shape
    if rhs is None:
        rhs = np.zeros(n, dtype=int)
    mat = np.column_stack([M, rhs]) % 5
    pivots = []
    for j in range(m):
        i = len(pivots)
        if not mat[i:, j].any():
            continue
        k = (mat[i:, j] != 0).argmax()+i
        mat[[i,k]] = mat[[k,i]]
        mat[i] = mat[i]*pow(int(mat[i,j]), -1, 5) % 5
        c = mat[:,j].copy()
        c[i] = 0
        mat = (mat-c[:,None]*mat[i]) % 5
        pivots.append(j)
    rank = len(pivots)
    a = np.zeros(m, dtype=int)
    a[pivots] = mat[:rank,-1]
    return rank, (None if mat[rank:,-1].any() else a)


def lift():
    z = np.array([[0,0,1,0,0,0], [0,1,0,0,0,0], [3,0,3,0,1,1],
                  [0,2,4,3,0,0], [0,4,0,2,2,2], [0,0,0,0,0,0]])
    h = np.array([1,0,1,1,1])
    x = sp.Symbol("x")
    f = sp.Poly(1+x**2+x**3+x**4, x, modulus=5)
    assert f.gcd(f.diff()).degree() == 0
    assert (3**2-1) % 5 and h[4] % 5
    assert solve(z[:3])[0] == 3 and solve(z)[0] == 5
    assert not divided(z, h, 5).any()
    J = jacobian(z, h)
    assert solve(J)[0] == 30
    assert solve(np.c_[J[:, :30], J[:, 36:]])[0] == 24
    assert solve(J[:, :30])[0] == 24
    print("Divided rank 30, rank 24 with C fixed, also 24 with C and H fixed.")
    for m in (5, 25):
        error = divided(z, h, 5*m)
        assert not (error % m).any()
        correction = solve(J[:, :30], -error//m)[1]
        assert correction is not None
        z[:5] += m*correction.reshape(5, 6)
    residual = divided(z, h, 625)
    assert not (residual % 125).any()
    assert solve(J, -residual//125)[1] is None
    print("The exact sextic vanishes modulo 625. The next correction is inconsistent.")
    print("Rows u,q,v,A,B,C at divided precision 125:")
    print(z)


if __name__ == "__main__":
    check_identity()
    family()
    local_test()
    lift()
