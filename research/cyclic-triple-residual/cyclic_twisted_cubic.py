"""Exact checks for cyclic-twisted-cubic.md and cyclic-twisted-fibers.md."""
from itertools import combinations, product

import sympy as sp

from cyclic_twisted_limits import check_chart, check_flexes, terms, k as kappa
from cyclic_twisted_pole import simple_zero


def scaling():
    e, X, Y, W, m, xi = sp.symbols("e X Y W m xi")
    x, y, w = e*X, e*Y/m, W
    assert sp.cancel(w**3+(x**3+m**3*y**3)/e**3-(X**3+Y**3+W**3)) == 0
    D = x**6+y**6+w**6
    values = [x*y/xi, y*w/xi, x*y*w**2/xi**2, y**3*w/xi**2, D/xi**3]
    orders = [min(i[0] for i in sp.Poly(p, e).monoms()) for p in values]
    assert orders == [2, 1, 2, 3, 0]
    assert values[-1].subs(e, 0) == (W**2/xi)**3
    assert sum(i-1 for i in [6, 6, 3, 3]) == 14 > 9
    # Residual map b^2/Q. If u double and v simple zeros of Q are
    # canceled, there are at most 3-u zeros and 4-u-v poles.
    survivors = []
    for n, u, v in product(range(1, 4), range(3), range(3)):
        degree = 6-2*u-v
        if degree < 4 or (n < 3 and u == 0):
            continue
        ramification = 3*n+(degree-(3-u))+(degree-(4-u-v))
        if ramification <= 2*degree:
            survivors.append((n, u, v, degree))
    assert survivors == [(1, 1, 0, 4)]
    # 4(b0-2A) = 2b0-2A and A is a flex.
    b0, A = sp.symbols("b0 A")
    assert sp.expand(4*(b0-2*A)-(2*b0-2*A)) == 2*b0-6*A
    print("Scaling and contact orders verified. Ramification leaves only 2A+T, degree 4.")


def orders():
    triples = list(product(range(1, 4), range(3), (2, 3, 6)))
    at_unit = [(e, d, j) for e, d, j in triples
               if d >= 1 and (e, d) != (3, 2) and j*(e-d) == 2*e]
    at_pole = [(e, d, j) for e, d, j in triples if j*(e-d) == 2*e+1]
    assert at_unit == [(3, 1, 3)]
    assert at_pole == [(1, 0, 3)]
    assert all(j == 2 and d == 0 for e, d, j in triples
               if j != 3 and (e, d) != (3, 2) and j*(e-d) == 2*e)
    print("At a unit away from Z only (3,1,3) survives. At a pole only (1,0,3) survives.")


def contact_six():
    b, t, z, l, p, h = sp.symbols("b t z l p h")
    Ht = 6*t**5+3*kappa*t**2
    tp = -6*b**5/Ht
    # Taylor expansion along the tangent at (1,b,t).
    for i in range(2, 7):
        value = sp.binomial(6, i)*b**(6-i) + sp.binomial(6, i)*t**(6-i)*tp**i
        if i <= 3:
            value += kappa*sp.binomial(3, i)*t**(3-i)*tp**i
        assert sp.cancel(sp.cancel(value/b**(6-i)).subs(b, 0) - sp.binomial(6, i)) == 0
    # In the b -> 0 limit use H(1,b,t)=0 before extracting the
    # constant coefficient. The local affine entries are p/b^3,
    # (p+l)/b^2 and t*p/b^3+tp*l/b^2.
    A, B, T = p/b**3, (p+l)/b**2, t*p/b**3+tp*l/b**2
    H, C, J, I, K = terms(A, B, T)
    def scale(expr, n):
        return sp.cancel(sp.cancel(b**n*expr).subs(b, 0))
    H0 = H-p**6/b**18*(1+t**6+kappa*t**3+b**6)
    regular = (p+l)**6-p**6-6*p**5*l
    assert sp.expand(scale(H0, 12)-regular) == 0
    assert sp.expand(scale(C, 11)-(1+t**3)*p**3*(p+l)) == 0
    assert scale(J, 12) == t**3*p**4
    assert scale(I, 12) == 0 and sp.expand(scale(K, 5)-p*(p+l)) == 0
    assert (regular+h*p**4).subs(p, 0) == l**6
    assert sp.gcd(sp.Poly(t**6+kappa*t**3+1, t), sp.Poly(1+t**3, t)).degree() == 0
    print("The scaled tangent gives the stated regular polynomial and polar numerator.")


def ordinary_flex():
    t, x, y, w, z, b = sp.symbols("t x y w z b")
    V = -1-t**6-kappa*t**3
    g = sp.diff(V, t)/(6*V)
    # Derivative of [C:J], with the nonzero factor b removed.
    D = 3*t**2*(1+t**3)-t**3*(g*(1+t**3)+3*t**2)
    flex = sp.Poly(28*t**6+191*t**3+28, t)
    assert sp.gcd(flex, sp.Poly(sp.cancel(D).as_numer_denom()[0], t)).degree() == 0
    # P=(1,b,0), Q=(0,0,1).
    H, C, J, I, K = terms(z, b*z, sp.Integer(1))
    H = sp.expand(H-(1+b**6)*z**6)
    quartic = sp.expand(kappa*y*(C*x+J*w))
    quadratic = sp.expand(kappa*(I*x*y*w**2+K*y**3*w))
    q = -H.coeff(z, 3)/quartic.coeff(z, 4)
    test = z**2*H.subs(z, q*z)+z*quartic.subs(z, q*z)+quadratic.subs(z, q*z)
    assert sp.expand(test).coeff(z, 5) == 0
    check = sp.cancel(sp.expand(test).coeff(z, 2)*quartic.coeff(z, 4)**2)
    assert sp.expand(check.subs(w, 0)-kappa**2*b**2*x**2*y**2*(1-kappa)) == 0
    print("The ordinary flex derivative and the remaining degree-two coefficient agree.")


def flex_divisors():
    origin = (0, 0)
    Ws = [(1, 0), (2, 0)]
    Ys = [(j, 1) for j in range(3)]
    def double_sum(D):
        return tuple(2*sum(col) % 3 for col in zip(*D))
    cases = set()
    for R in product(range(3), repeat=2):
        if R == origin:
            continue
        # Off R, only the two W's are possible at a nonflex.
        # Count R once ordinarily and twice at a coordinate zero.
        fixed = [T for T in Ws if T != R]
        allowed = fixed+[R]*(1+int(R in Ws+Ys))
        assert not any(double_sum(D) == R for D in combinations(allowed, 3))
        for D in combinations(Ws+Ys+[R], 3):
            if double_sum(D) == R:
                assert any(T in Ys and T != R and D.count(T) == 1 for T in D)
                cases.add((R, tuple(sorted(D))))
    assert len(cases) == 12
    print("No nonflex divisor. All 12 contact-six divisors have a simple Y away from R.")


if __name__ == "__main__":
    check_chart()
    check_flexes()
    scaling()
    orders()
    contact_six()
    ordinary_flex()
    flex_divisors()
    simple_zero()
