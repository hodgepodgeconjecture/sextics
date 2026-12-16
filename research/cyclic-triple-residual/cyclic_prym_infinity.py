"""Exact arithmetic for the shape-infinity obstruction, using SymPy.

Prepared with OpenAI Codex assistance.
"""
import sympy as sp


def surface_forms():
    def monomials(a, b, j):
        bound = 6*(6-j)-6
        return [(i, l) for i in range(bound//2+1) for l in range(bound//3+1)
                if 2*i+3*l <= bound and (i+1) % 6 == a and (l+1) % 6 == b]

    assert monomials(1, 5, 1) == [(0, 4), (6, 4)]
    assert monomials(0, 5, 1) == [(5, 4)]
    assert monomials(2, 4, 2) == [(1, 3)]
    assert monomials(2, 0, 2) == [(1, 5)]
    r, t = sp.symbols("r pi")
    p, n = r**6, t**6
    f, g, h = 9*n-p, 2*(1-3*p), (4*p**2-p-3*n)/n
    a, b = t**4/r**4, t**2/r**4
    da = (a.diff(r)*g*n.diff(t)-a.diff(t)*f*p.diff(r))/3
    db = t**2*(b.diff(r)*h*n.diff(t)-b.diff(t)*g*p.diff(r))/3
    assert sp.expand(da-8*r**7*t**3+24*r*t**9+16*t**9/r**5) == 0
    assert sp.expand(db+8*r**7*t**3-24*t**9/r**5) == 0
    shifts = [(3, 2, 0, 1, 1), (2, 2, 0, 1, 1), (1, 3, 0, 0, 3)]
    assert [tuple((a-b) % 6 for a, b in zip((3, 1, 1, 1, 1), e))
            for e in shifts] == [(0, 5, 1, 0, 0), (1, 5, 1, 0, 0), (2, 4, 1, 1, 4)]
    print("Monomial bounds, both derivatives and the three shifts verified")


def remainders():
    X, U, V = sp.symbols("X U V")
    M, N = X**2 - U, X**3 - 3*U*X + V

    def rows(pair):
        A, B = pair
        out = []
        for P in [N, M]:
            g = V*P.diff(U) + 6*U**2*P.diff(V)
            rem = sp.rem(B*P.diff(X) - A*g, P, X)
            out.extend(rem.coeff(X, i) for i in range(sp.degree(P, X)))
        return out

    a0, a1, a2, b0, b1, b2, b3 = sp.symbols("a0 a1 a2 b0 b1 b2 b3")
    pair = (a0+a1*X+a2*X**2, X*(b0+b1*X+b2*X**2+b3*X**3))
    mat = sp.Matrix(rows(pair)).jacobian([a1, a2, b1, b2, b3])
    determinant = -27*U*V**2*(4*U**3-V**2)**2
    assert sp.expand(mat.det() - determinant) == 0
    first = (-2*X**2/V, X*(V+U*X-X**3)/V)
    w = -(V-2*U*X)**2/(2*X**2*V)
    second = (sp.cancel(w*first[0]), sp.cancel(w*first[1]-M*N/(2*U*X)))
    for (A, B), initial in [(first, (0, 1)), (second, (1, -V/(2*U)))]:
        assert all(x == 0 for x in rows((A, B)))
        assert sp.degree(A, X) <= 2 and sp.degree(B, X) <= 4
        assert (A.subs(X, 0), sp.cancel(B/X).subs(X, 0)) == initial
        assert B.subs(X, 0) == 0


def coordinates():
    p, r, t, z = sp.symbols("p r t z")
    n = t**6
    D = p**2-4*p**3-4*n+18*p*n-27*n**2
    X = p/(t**2*z)
    U = (p**2-3*n)/(t**4*z**2)
    V = (2*p**3-9*n*p+27*n**2)/(t**6*z**3)
    M = X**2-U
    N = X**3-3*U*X+V

    def zero(expr):
        num = sp.cancel(expr).as_numer_denom()[0]
        assert sp.rem(num, z**6-D, z) == 0

    def d(expr, var):
        return sp.cancel(expr.diff(var)+expr.diff(z)*z*D.diff(var)/(6*D))

    zero(V**2-4*U**3+27)
    zero(M-3*t**2/z**2)
    zero(N-27*n/z**3)
    zero(X*N/(3*M**2)-p)
    zero(N**2/(27*M**3)-n)
    zero(r**(-3)*t**5*M*X/(N*V)*r**6 - p*r**3/(9*t*V))
    for var in (p, t):
        eta = sp.cancel(d(U, var)/V)
        lam = -((9*n-p)*n.diff(var)+2*(p**2-3*n)*p.diff(var))/(9*t**4*z**5)
        zero(lam+(d(M, var)+X*M*eta)/N)
        scale = 6*r**5 if var == p else 1
        first = sp.cancel(scale*r**3*lam/(9*t*V))
        second = sp.cancel(-(V-2*U*X)**2*first/(2*X**2*V)
                           - scale*t**5*eta/(6*U*r**9))
        first, second = (sp.cancel(expr.subs(p, r**6)) for expr in (first, second))

        def leading(expr, degree):
            coeff = sp.cancel(expr/t**degree).subs(t, 0)
            assert not coeff.has(sp.nan, sp.zoo)
            return coeff

        if var == p:
            assert sp.cancel(leading(first, 1)+2*r**2/(27*z**2)) == 0
            leading(second, 11)
        else:
            leading(first, 6)
            assert sp.cancel(leading(second, 10)-z**3/(3*r**27)) == 0
    zero(sp.cancel(2*U/(t**2*V)).subs(t, 0)-z/p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    surface_forms()
    remainders()
    coordinates()
    print("Remainders, elliptic coordinates and leading coefficients verified.")
