"""Exact sheet and critical-value tests for cyclic-prym-sheets.md.

Prepared with OpenAI Codex assistance. The separate proof explains
why this single transverse coefficient line gives the full group.
"""
from collections import Counter
from math import prod

import numpy as np
import sympy as sp

from cyclic_five_direction_growth import rank
from cyclic_two_parameter_simplicity import layers


def box_factors():
    # h = r^i c^j d^l, weighted by 2,3,3.
    rows = Counter()
    tests = set()
    for i, v, t, j, l, w in layers()[0]:
        degree = 2*i+3*(j+l)
        a, b = divmod(degree+w+3, 6)
        assert b == 0 and t in (0, 3) and degree <= 6*a-3 <= 15
        assert degree+4*(5-a) < 28
        rows[a, t] += 1
        tests.add((i, j, l))
    assert sorted(rows.items()) == [
        ((1, 0), 2), ((1, 3), 4), ((2, 0), 18), ((2, 3), 4), ((3, 0), 13)]
    assert {(i, 0, j) for j, n in ((1, 4), (2, 2)) for i in range(n)} <= tests
    assert prod([6, 12, 18]) == 72*prod([2, 3, 3])
    print("All 41 trace weights and six holomorphic curve factors checked")


r, c, d, k, L, m = sp.symbols("r c d k L m")


def polynomials():
    ell = k*(r**3+r*d+c*d)
    M = r**6+k*(r**3*c*d+r**2*c*d+r*d**3)
    n = c**6+d**6
    U = L-r**3-r*d
    N = d**12+U**6
    Q = ((1-k)*r**6-k*r**5+k*L*(r**3+r**2)-m
         + k*r*d**3-k*r**3*(r+1)*d)
    assert sp.expand((ell-k*L).subs(c, U/d)) == 0
    assert sp.expand((M-m).subs(c, U/d)-Q) == 0
    assert sp.expand(n.subs(c, U/d)*d**6-N) == 0
    S = Q.diff(r)*(d*N.diff(d)-6*N)-Q.diff(d)*d*N.diff(r)
    J = sp.Matrix([ell, M, n]).jacobian((r, c, d)).det()
    assert sp.cancel(J.subs(c, U/d) + k*S/d**6) == 0
    for f, w, j in ((Q, 18, 3), (S, 75, 15)):
        assert max(3*a+5*b for a, b in sp.Poly(f, r, d).monoms()) == w
        assert sp.degree(f, d) == j
    assert (18*15+75*3-5*15*3)//3 == 90
    special = {L: 1, m: 2, k: sp.Rational(5, 7)}
    return (7*Q.subs(special)).expand(), (7*S.subs(special)).expand()


def pair_chart():
    z, t, T, x, X, Y = sp.symbols("z t T x X Y")
    one = z*t, z*x, z
    two = z*T, z*X, z*Y

    def delta(f):
        return sp.expand(f.subs(dict(zip((r, c, d), one))) -
                         f.subs(dict(zip((r, c, d), two))))

    scale = (T*Y+X*Y-t-x)/(t**3-T**3)
    assert delta(c**6+d**6).expand() == (z**6*(x**6+1-X**6-Y**6)).expand()
    assert sp.cancel(delta(r**3+r*d+c*d).subs(z, scale)) == 0
    mixed = r**3*c*d+r**2*c*d+r*d**3
    coeff = -delta(r**6)/delta(mixed)
    assert sp.cancel(delta(r**6+k*mixed).subs(k, coeff)) == 0
    special = {x: 0, X: 0, Y: 1, t: 1, T: 2}
    assert scale.subs(special) == -sp.Rational(1, 7)
    assert coeff.subs(z, scale).subs(special) == -sp.Rational(9, 7)
    print("Two-sheet chart and rational specialization checked")


def critical(Q, S):
    q0 = sp.Poly(Q.subs(d, 0), r)
    assert q0.degree() == 6 and q0.is_sqf and q0.TC()
    assert q0.gcd(sp.Poly(1-r**3, r)).degree() == 0
    R = sp.Poly(sp.resultant(Q, S, d), r)
    assert R.degree() == 90 and R.TC() and abs(R.LC()) == 110592000000
    G = sp.Poly(sp.subresultants(Q, S, d)[-2], d)
    assert G.degree() == 1
    A, B = G.all_coeffs()
    for p in (1009, 10007):
        mod = R.set_modulus(p)
        assert mod.degree() == 90 and mod.TC() and mod.is_sqf

        def pol(x):
            return sp.Poly(x, r, modulus=p).rem(mod)

        dd = (-pol(B) * pol(A).invert(mod)).rem(mod)
        cc = (pol(1-r**3) * dd.invert(mod)-pol(r)).rem(mod)
        def power6(x):
            cube = x.rem(mod)**3
            return (cube.rem(mod)**2).rem(mod)

        n = (power6(cc)+power6(dd)).rem(mod)
        # Check that the displayed d actually solves both equations modulo R.
        for f in (Q, S):
            rem = pol(0)
            for coef in sp.Poly(f, d).all_coeffs():
                rem = (rem*dd+pol(coef)).rem(mod)
            assert rem.is_zero
        # Multiplication by n on F_p[r]/R. Its first 90 powers on 1
        # are independent exactly when n separates the 90 geometric points.
        M = np.zeros((90, 90), dtype=np.int64)
        M[0] = [int(n.nth(i)) for i in range(90)]
        relation = np.array([int(q) for q in mod.monic().all_coeffs()[:0:-1]])
        for i in range(1, 90):
            M[i, 1:] = M[i-1, :-1]
            M[i] = (M[i]-M[i-1, -1]*relation) % p
        values = np.zeros_like(M)
        values[0, 0] = 1
        for i in range(1, 90):
            values[i] = values[i-1] @ M % p
        assert rank(values, p) == 90
        print("90 simple critical points and 90 distinct finite values modulo", p)
    poles = [6]*6+[6, 30]
    assert sum(poles) == 72 and sum(a-1 for a in poles) == 64
    assert -2*72+90+64 == 2*6-2
    print("Projection degree 72, genus six")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    box_factors()
    pair_chart()
    critical(*polynomials())
