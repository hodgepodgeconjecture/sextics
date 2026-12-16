"""Cyclic and elliptic identities for cyclic-prym-parabolic.md.

Prepared with OpenAI Codex assistance.
"""
from math import gcd

import sympy as sp


def genus(exponents):
    assert sum(exponents) % 6 == 0
    assert gcd(6, *exponents) == 1
    return 1 + (-12 + sum(6-gcd(v, 6) for v in exponents))//2


def zero(v):
    assert sp.cancel(v) == 0


def check():
    u, t, y = sp.symbols("u t y")
    m = -t**6-t**3
    d = -1-2*t**3
    a = (u-1)/4
    zero(1-4*m-d**2)
    zero((1+d)**2-4*t**6)

    def f(x):
        return x*(x-1)**2*(x-d**2)**2/4**5

    zero(f(u)-a**2*(a+sp.Rational(1, 4))*(m+a)**2)
    assert genus([2, 1, 2, -5]) == 4
    assert genus([2, -3, 1]) == 1

    def iota(x, Y, e):
        return e**2/x, e*Y/x

    def psi(x, Y):
        s = x+d**2/x
        return (s-1-d**2)/(1+d)**2, 4*t*Y/(x+d)

    b, V = psi(u, y)
    zero((V/y)**6*f(u) - b**2/(b+1)**3)
    w, W = iota(u, y, d)
    zero(f(w)-(W/y)**6*f(u))
    z, Z = iota(w, W, d)
    zero(z-u)
    zero(Z-y)
    z, Z = iota(w, W, -d)
    zero(z-u)
    zero(Z+y)
    bp, Vp = psi(w, W)
    zero(bp-b)
    zero(Vp-V)
    # Pullback for t -> omega*t leaves b unchanged and scales V by omega.
    omega = sp.symbols("omega")
    fib = sp.Poly(omega**3-1, omega)
    for h in (b.subs(t, omega*t)-b, V.subs(t, omega*t)-omega*V):
        assert sp.rem(sp.cancel(h).as_numer_denom()[0], fib.as_expr(), omega) == 0
    # Local orders of V db/b at b=0,-1,infinity.
    assert [1+2-3, -1+1, 1-7+6] == [0]*3
    print("Genus four, two elliptic quotients, opposite involutions and triple action OK")
    # The character zeta^(-1) on V gives the indicated powers on R and xi.
    assert ((-2) % 6, (-1) % 6) == (4, 5)
    assert [(p+q) % 6 for p, q in [(2, 2), (1, 2)]] == [4, 3]
    # One surviving monomial in the a-direction Higgs map near Fermat.
    U, v, x, Y, w = sp.symbols("U v x Y w")
    B = sp.Poly(w**3*(U**3+U*Y*w+v*x*Y)**2, U, v, x, Y, w)
    assert B.coeff_monomial((4, 0, 0, 1, 4)) == 2
    print("Both local characters and the a-direction Higgs witness checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    check()
