"""Opposite-character graph identities, including the moving coordinate.

Run with assertions enabled. Prepared with OpenAI Codex assistance.
"""
from collections import defaultdict

import sympy as sp

from small_denominator_bound import monomials, polynomial, source, weight


def labels():
    r, c, d, s, w, T = sp.symbols("r c d s w T")
    u, v, t, x, y, z = sp.symbols("u v t x y z")
    axes = u, v, t, x, y, z
    subs = dict(zip(axes, (r*w**2, 1, T, c*w**3, d*w**3, w)))
    k = sp.Rational(5, 7)
    ell = k*(r**3+r*d+c*d)
    m = r**6+k*(r**3*c*d+r**2*c*d+r*d**3)
    n = c**6+d**6
    F = T**6+ell*s*T**3+1+s+m*s**2+n*s**3
    P = sum(q*sp.prod(b**j for b, j in zip(axes, e))
            for e, q in polynomial.items())
    assert source == (3, 0, 0, 3, 0, 0)
    assert sp.expand(P.subs(subs)-7*F.subs(s, w**6)) == 0
    rows = defaultdict(dict)
    for e in monomials(6):
        if max(e) > 4 or weight(e) != (1, 0, 1):
            continue
        i, _, j, l, h, b = e
        power, rem = divmod(3+2*i+3*l+3*h+b, 6)
        assert rem == 0
        N = sp.prod(b**j for b, j in zip(axes, e))
        factor = r**i*c**l*d**h
        assert w**3*N.subs(subs) == factor*w**(6*power)*T**j
        assert factor not in rows[power, j]
        rows[power, j][factor] = N
    assert {s: len(v) for s, v in rows.items()} == {
        (1, 1): 4, (2, 1): 15, (3, 1): 4, (1, 4): 3}
    assert set(rows[1, 4]) == {r, c, d}
    for h in (r, c, d):
        B = sp.Poly(h*ell/2, r, c, d)
        combined = rows[1, 4][h]
        for (i, j, l), coef in B.terms():
            combined += coef*rows[2, 1][r**i*c**j*d**l]
        assert sp.expand(w**3*combined.subs(subs)-h*w**6*T*(
                         T**3+ell*w**6/2)) == 0
        assert sp.expand(combined-rows[1, 4][h]/t**3*(
                         t**3+k*(u**3+u*y*z+v*x*y)/2)) == 0
    print("All 26 labels, row counts 4, 15, 4, 3 and three simple combinations OK")


def small_multipliers():
    u, v, T, x, y, w = axes = sp.symbols("u v T x y w")
    F = sum(q*sp.prod(b**j for b, j in zip(axes, e))
            for e, q in polynomial.items())/7
    ell = sp.Rational(5, 7)*(u**3+u*y*w+v*x*y)
    assert sp.expand(F.diff(T)-6*T**2*(T**3+ell/2)) == 0
    leading = set()
    for j, expected in ((1, 3), (2, 8)):
        count = 0
        for e in monomials(j+1):
            if e[2] or weight(e) != (0, 0, 1):
                continue
            H = sp.prod(b**s for b, s in zip(axes, e))
            N = H*T**(2-j)*(T**3+ell/2)
            poly = sp.Poly(N, *axes)
            assert all(sum(m) == 6 and max(m) <= 4
                       and weight(m) == (2-j, 0, 1) for m in poly.monoms())
            top, = [m for m in poly.monoms() if m[2] == 5-j]
            assert poly.coeff_monomial(top) == 1
            leading.add(top)
            U = H/(6*T**j)
            assert sp.cancel(U*F.diff(T)-N) == 0
            assert sp.cancel(U.diff(T)+sp.Rational(j, 6)*H/T**(j+1)) == 0
            count += 1
        assert count == expected
    assert len(leading) == 11
    print("All three quadratic and eight cubic multipliers checked")


def identities():
    C, p, m, ell, n, a = sp.symbols("C p m ell n a")
    b = m-ell**2/4
    D = C**2*p**2-4*p**3-4*C**3*n+18*C*n*p-27*n**2
    f = (p-b)**5*(p-m)**4*D
    g = (p-b)*(p-m)**2*D**5
    assert sp.expand(f*g-((p-b)*(p-m)*D)**6) == 0
    normal = {m: m/C**2, ell: ell/C, p: p/C**2, n: n/C**3, C: 1}
    assert sp.cancel(f.xreplace(normal)*C**24-f) == 0
    def div(i, H):
        return H.diff(i)-H*f.diff(i)/(6*f)
    first = div(ell, ell)
    second = div(m, ell)
    assert sp.cancel(first-1+5*ell**2/(12*(p-b))) == 0
    assert sp.cancel(second-ell*(5/(p-b)+4/(p-m))/6) == 0
    assert sp.cancel(first+ell*second/2-1-ell**2/(3*(p-m))) == 0
    P = m+a*ell**2
    Delta = D.subs(p, P)
    twist = a**4*(a+sp.Rational(1, 4))**5*Delta
    assert sp.cancel(f.subs(p, P)-ell**18*twist) == 0
    # Pulling a parameter derivative through p=m+a ell^2 adds a
    # relative exact derivative, including the varying Jacobian.
    for i in (C, m, n, ell):
        moved = div(i, ell)+div(p, ell*P.diff(i).subs(a, (p-m)/ell**2))
        assert sp.cancel(moved.subs(p, P)/ell+Delta.diff(i)/(6*Delta)) == 0
    print("Two reciprocal covers, coefficient normalization and all derivatives OK")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    labels()
    small_multipliers()
    identities()
