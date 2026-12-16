"""Exact checks for the vertical-support argument. Requires SymPy."""

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


def transport():
    s, T, ell, m, n, p = sp.symbols("s T ell m n p")
    b = m-ell**2/4
    P = 4*p**2+(36*n-1)*p-15*n
    D = p**2-4*p**3-4*n+18*n*p-27*n**2
    L = ell*(4*m-ell**2/2+18*n-sp.Rational(1, 2))
    R = 2*n*(27*n-1)

    def W(f):
        return L*f.diff(ell) + P.subs(p, m)*f.diff(m) + R*f.diff(n)

    zero(W(b)-P.subs(p, b))
    zero(W(D)+P*D.diff(p)-(12*p+108*n-2)*D)
    F = T**6+ell*s*T**3+1+s+m*s**2+n*s**3
    G = 2*m*s+6*n*s**2+18*n*s-s-1+ell*T**3
    B = (ell**2-18*n*s+1)/6
    alpha = (ell**2-6*m-54*n+1)/3

    def lift(f):
        return W(f)-G*f.diff(s)+B*T*f.diff(T)

    zero(lift(F)-(1-18*n*s)*F)
    zero(-G.diff(s)+2*B-(1-18*n*s)-alpha)
    # Check the same derivative on ds with T=T(s).
    FT = F.diff(T)
    dg = G.diff(s)*FT-G.diff(T)*F.diff(s)
    zero((B-alpha)*FT-lift(FT)-dg)
    zero((alpha+sp.Rational(2, 3)*L/ell).cancel().subs({ell: 0, m: 0, n: 0}))
    print("polynomial lift, negative differential and order 2/3 checked")


def discriminant():
    s, p, n, h, b = sp.symbols("s p n h b")
    M = 1+s+p*s**2+n*s**3
    D = p**2-4*p**3-4*n+18*n*p-27*n**2
    zero(sp.discriminant(M, s)-D)
    sub = {p: -(2*h+3)/h**2, n: (h+2)/h**3}
    zero(D.subs(sub))
    zero(M.subs(sub).subs(s, h))
    zero(M.diff(s).subs(sub).subs(s, h))
    zero((2*(1-3*b)-h*(9*n-b)-(h-6)*(b-p)).subs(sub))
    print("normalized double-zero pairing checked")


def filtration():
    b, m, n, t = sp.symbols("b m n t")
    f = sp.Function("f")(b, m, n)
    am, ab = sp.Rational(2, 3), sp.Rational(5, 6)

    def D(x):
        return x**2-4*x**3-4*n+18*n*x-27*n**2

    def P(x):
        return 4*x**2+(36*n-1)*x-15*n

    T0 = (P(b)*f.diff(b)+P(m)*f.diff(m)+2*n*(27*n-1)*f.diff(n)
          + (28*b+32*m+864*n-19)*f/6)
    U = (am+sp.Rational(1, 6))*D(m).diff(m)-ab*D(m)/(b-m)
    V = am*D(b)/(b-m)
    C = am*(sp.Rational(5, 12)*D(m).diff(m, 2)-4*ab*(b-m))
    adj = (D(m)*f).diff(m, 2)-(U*f).diff(m)-(V*f).diff(b)+C*f
    L = sp.expand(3*adj-2*T0)
    for term, weight, value in [
        (f.diff(b), 0, 0), (f.diff(m), 1, 9*m), (f.diff(n), 2, 4*n),
        (f.diff(m, 2), 2, 3*(m**2-4*n)), (f, 0, 7)
    ]:
        a = L.coeff(term)
        num, den = sp.cancel(a.subs({m: t*m, n: t**2*n})/t**weight).as_numer_denom()
        assert den.subs(t, 0) != 0
        zero((num-value*den).subs(t, 0))
        L -= a*term
        L = sp.expand(L)
    zero(L)
    print("weighted leading operator and constant 7 checked")


if __name__ == "__main__":
    transport()
    discriminant()
    filtration()
