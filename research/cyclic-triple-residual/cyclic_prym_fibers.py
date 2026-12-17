"""Exact algebra for the elliptic fibers of the two Prym invariants.

Prepared with OpenAI Codex assistance. Run with Python 3.10+ and SymPy.
"""

import sympy as sp

k = sp.Rational(5, 7)
y, H = sp.symbols("y H")


def data(Z, a):
    w = Z**6 - 4
    D = w - 4*a*k**2
    b = a*k**2*w/D
    c = a*k**2*(w+2*k)/D
    d = k**2*(1+a*(w+4*k))/D
    h = 3*c*Z/k
    ell = (3*k-6*b*c/k)/Z
    return b, c, d, h, ell


def identities():
    # Keep the coefficients formal for the change of the elliptic variable.
    b, c, d, Z, U, x, R, r, q, S = sp.symbols("b c d Z U x R r q S")
    A = (k*x*y+b*y**2)/Z**2
    B = (k*y**3+2*c*x*y**2)/Z
    C = 1+x**6+y**6+d*x**2*y**2
    h = 3*c*Z/k
    ell = (3*k-6*b*c/k)/Z
    assert sp.expand(A**2+3*B - ((A+h*y)**2-h**2*y**2+ell*y**3)) == 0
    assert sp.expand((A**2+3*B).diff(x)-2*k*y*(A+h*y)/Z**2) == 0
    assert sp.cancel(((Z**2*(H-h*y)/y-b*y)/k).subs(H, A+h*y)-x) == 0
    # The normalization of the discriminant uses r=Z*R.
    i, j, l = sp.symbols("i j l")
    g = -r**3+i*r**2+j*r+l
    I = i**2+3*j
    J = 3*I*i-i**3+27*l
    assert sp.expand(27*sp.discriminant(g, r)-4*I**3+J**2) == 0
    assert sp.expand(sp.discriminant(g.subs(r, Z*R), R)
                     - Z**6*sp.discriminant(g, r)) == 0
    a = sp.Symbol("a")
    w = Z**6-4
    D = w-4*a*k**2
    Q = (D*(1+x**6+y**6-Z**3*R**3+k*R**2*x*y+k*R*y**3)
         + k**2*y**2*(x**2+a*(w*(R+x)**2+4*k*x*(R+x))))
    b0, c0, d0, h0, l0 = data(Z, a)
    cubic = (-r**3+A*r**2+B*r+C).subs({b: b0, c: c0, d: d0, r: Z*R})
    assert sp.cancel(D*cubic-Q) == 0
    aa = w/(k*((w+2*k)*q+4*k))
    assert sp.cancel((k/c0).subs(a, aa)-q) == 0
    assert sp.cancel(D.subs(a, aa)-w*(w+2*k)*q/((w+2*k)*q+4*k)) == 0
    assert sp.cancel(d0.subs(a, aa)-k/q-k**2*(q+2)/(w*q)) == 0
    sigma = k*(q**3-2*w*q/(w+2*k))/(9*Z**4)
    assert sp.cancel((l0/h0**3).subs(a, aa)-sigma) == 0
    T, delta = sp.symbols("T delta")
    X, Y = -delta*r, delta*T
    assert sp.expand(Y**2-X**3-X**2-delta**2
                     -delta**2*(T**2-1-r**2+delta*r**3)) == 0
    assert sp.cancel((H**2-U-h**2*y**2+ell*y**3).subs(
        {H: S*T, U: S**2, y: S*r/h}) - S**2*(T**2-1-r**2+ell*S*r**3/h**3)) == 0
    print("Cubic, elliptic equation, Jacobian and parameter identities checked")


def critical_values(a, p=1009):
    Z, U = sp.Integer(2), sp.Integer(2)
    b, c, d, h, ell = data(Z, sp.Integer(a))
    f = U+h**2*y**2-ell*y**3
    x = (Z**2*(H-h*y)/y-b*y)/k
    A = H-h*y
    W = 3*U*A-A**3+27*(1+x**6+y**6+d*x**2*y**2)
    num = sp.Poly(sp.expand(W*y**6), H)
    rem = num.rem(sp.Poly(H**2-f, H))

    def reduce_mod(g):
        den, poly = sp.Poly(g, y, domain=sp.QQ).clear_denoms(convert=True)
        return poly.set_modulus(p).mul_ground(pow(int(den), -1, p))

    F, P, Q, t = map(reduce_mod, (f, rem.nth(0), rem.nth(1), y))
    assert [x.degree() for x in (F, P, Q)] == [3, 12, 10]
    assert F.gcd(F.diff()).degree() == 0
    assert P.nth(0) != 0 and Q.nth(0) == 0
    E0 = 2*F*(t*Q.diff()-6*Q)+t*F.diff()*Q
    E1 = 2*(t*P.diff()-6*P)
    N = E0**2-F*E1**2
    assert [x.degree() for x in (E0, E1, N)] == [13, 12, 27]
    assert N.gcd(N.diff()*F*E1*t).degree() == 0
    value = (P*E1-E0*Q)*(E1*t**6).invert(N) % N
    v = sp.Symbol("v")
    char = sp.Poly(sp.resultant(N.as_expr(), v-value.as_expr(), y),
                   v, modulus=p).monic()
    assert char.degree() == 27 and char.gcd(char.diff()).degree() == 0
    assert char.gcd(sp.Poly(v**2-4*U**3, v, modulus=p)).degree() == 0
    coeffs = (int(char.nth(26)) % p, int(char.nth(0)) % p)
    print(f"27 distinct critical values at Z=2 U=2 a={a} mod {p}, "
          f"coefficients in degrees 26 and 0 {coeffs}")
    return coeffs


def marks():
    w, Z = sp.symbols("w Z")
    # A simple zero of 1+4a on the generic sigma curve.
    m = -4*(k**2+w)/(k*(w+2*k))
    sigma = (k*(m**3-2*w*m/(w+2*k))/(9*Z**4)).subs(w, Z**6-4)
    assert sp.cancel(sigma.diff(Z)) != 0
    # Finite simple zeros of ell on the two marks.
    p = (w+k**2)**2-k**2*w*(w+2*k)/8
    assert sp.expand(19208*p) == 17983*w**2+17850*w+5000
    assert sp.discriminant(p, w) != 0
    bad = w*(w+4)*(w+2*k)*(w+k**2)*((k*w)**6+(4*(w+k**2))**6)
    assert sp.gcd(p, bad) == 1
    assert sp.factor(w*(w+2*k)-8*k**2) == sp.factor((w-2*k)*(w+4*k))
    # The chart A=0 for the exceptional point with T=r.
    t, v = sp.symbols("t v")
    b = v**2*t
    w0 = v**3*t
    c = sp.expand(b*(1+2*k/w0))
    d = k**2/w0+b*(1+2*k/w0)**2
    assert sp.cancel(b*c).subs(v, 0) == 0
    assert sp.cancel(d*b**2/k**2).subs(v, 0) == 4*t
    print("Kummer marks and the exceptional A=0 chart checked")


if __name__ == "__main__":
    identities()
    assert critical_values(1) == (677, 719)
    assert critical_values(2) == (279, 224)
    marks()
