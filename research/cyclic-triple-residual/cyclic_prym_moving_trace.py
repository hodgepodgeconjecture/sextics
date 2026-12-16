"""Local equations in cyclic-prym-moving-trace.md. Prepared with OpenAI Codex assistance."""

import sympy as sp


def check_trace():
    r, p, pi, a, alpha, b, eps, q, u = sp.symbols("r p pi a alpha b eps q u")
    cb, b3 = b/eps**2, b**3/eps**3
    k = (r**3 + r**2)*pi**2*cb + r*pi**3*b3
    ell = r**3 + r*pi*b/eps + pi**2*cb
    polynomial = r**6 + alpha*k + alpha**2*a*ell**2 - p
    scaled = (q**12*polynomial).subs({eps: q**3, r: u/q**2})
    expected = (u**6 + alpha*((u**3 + q**2*u**2)*pi**2*b + q*u*pi**3*b**3)
                + alpha**2*a*(u**3 + q*u*pi*b + pi**2*b)**2 - q**12*p)
    assert sp.expand(scaled - expected) == 0
    poly = sp.Poly(scaled, u, q)
    assert poly.degree(u) == 6 and poly.coeff_monomial(u**6) == 1 + alpha**2*a
    rotation = -k/(6*r**5)
    assert sp.diff(polynomial.subs(r, r + alpha*rotation), alpha).subs(alpha, 0) == 0

    def derivative(f):
        # b^6 = eps^6 - 1 locally, with b a unit.
        return sp.diff(f, eps) + eps**5/b**5*sp.diff(f, b)

    dc, db = derivative(cb), derivative(b3)
    assert (eps**3 * dc).expand().subs(eps, 0) == -2*b
    assert (eps**4 * db).expand().subs(eps, 0) == -3*b**3
    f = sp.symbols("F:9")
    h = sp.symbols("J:9")
    series = sum(fi*r**i for i, fi in enumerate(f))
    remainder = sum(hi*r**i for i, hi in enumerate(h))
    m_coeffs = sp.symbols("M:9")
    n_coeffs = sp.symbols("N:9")
    mixed_m = sum(mi*r**i for i, mi in enumerate(m_coeffs))
    mixed_n = sum(ni*r**i for i, ni in enumerate(n_coeffs))
    bounds, conditions = [], []
    for j in [1, 2, 3, 4]:
        m = (2*j + 2)//3
        assert 0 <= 3*m - 2*j < 3 and m < 4
        bounds.append(m)
        # At p=0 only zero r-degree survives the trace. The M,N symbols are
        # regular coefficients in eps, with no eps derivatives in this term.
        weighted = (r**j*(remainder + series*derivative(rotation)
                         + rotation*sp.diff(mixed_m, r) + mixed_n*sp.diff(rotation, pi))
                    + j*r**(j-1)*rotation*mixed_m)
        numerator = sp.Poly((r**(5-j)*weighted).expand(), r)
        assert j - 5 > -6 and numerator.nth(0) != 0
        trace = (6*eps**m*numerator.nth(5-j)).expand()
        assert not trace.has(*h)
        assert sp.Poly((eps**(4-m)*trace).expand(), eps).nth(0) == 3*pi**3*b**3*f[4-j]
        conditions.append(f[4-j])
    matrix = sp.Matrix(conditions).jacobian(f)
    assert matrix.rref()[1] == (0, 1, 2, 3) and matrix[:, 4:].is_zero_matrix
    print("moment bounds", bounds, "force F0 = F1 = F2 = F3 = 0")


def check_elliptic():
    pi, lam = sp.symbols("pi lambda")
    n, q = pi**6, pi**2
    disc = -4*n - 27*n**2  # D at p=0

    def differential(x, y):
        # z^5 times d(x/z^2)/(y/z^3) on the p=0 curve.
        return sp.cancel((disc*sp.diff(x, pi) - x*sp.diff(disc, pi)/3)/y)

    d0 = differential(1, 2 + 27*n)
    dinf = differential(-3*n/q**2, 27*n**2/q**3)
    dstar = differential(lam**2*(q+3*q**2), -lam**3*(6*q**2 + 9*q**3))
    assert d0 == 2*sp.diff(n, pi)/3
    assert sp.cancel(dinf/d0) == -3*pi**2/2
    assert sp.cancel(lam*dstar - d0 - dinf) == 0
    print("elliptic differential ratios verified at p = 0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    check_trace()
    check_elliptic()
