"""Three subspaces, moving marks and the two special polynomial choices.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""
from itertools import product
from math import gcd

import sympy as sp


def zero(value):
    assert sp.cancel(value) == 0, value


def ceil6(n):
    return -((-n)//6)


def orders():
    for d, e in product(range(-41, 42), range(1, 13)):
        if e*d % 6 == 0:
            top = -ceil6(d)
            up = e*(top+1)-1+e*d//6
            assert 0 <= up < e
    m = (2, 3, 1)
    for d, f, i in product(range(-40, 41), range(49), range(3)):
        z = ceil6(d)-ceil6(d-m[i]*f)
        assert 0 <= z <= f
        assert ceil6(d+(4, -3, -1)[i]*f) == ceil6(d)+f*(i == 0)-z
        for b in range(13):
            assert b-ceil6(d-m[i]*f) == (m[i]*(b+f)+(6-m[i])*b-d)//6
        for shift in (-3, 1, 4):
            assert ceil6(d+6*shift)-ceil6(d+6*shift-m[i]*f) == z
    print("Signed orders, base multiplicities and sixth powers verified")


def elliptic():
    x, y, r, t, z, w = sp.symbols("x y r t z w")
    power = t**4*(1+t)**3
    zero((r*x**2/y)**6-r**6*(x**3)**4/(y**2)**3)
    zero(x**2/y**2-sp.Rational(2, 3)*(3*x**2/(2*y))/y)
    xx = w**2/(t*(1+t))
    yy = w**3/(t**2*(1+t))
    zero((xx**3).subs(w**6, power)-t)
    zero((yy**2).subs(w**6, power)-1-t)
    zero((xx**2*yy/w).subs(w**6, power)-1)
    # Subtract the cubic rotation on E. Work modulo z^2+z+1.
    lam = 1-z
    a = (2*y/(lam*x))**2-(1+z)*x
    b = (x**3+4)/(lam**2*x**2)
    zero(sp.rem(sp.cancel((a-b).subs(y**2, x**3+1)*lam**2*x**2), z**2+z+1, z))
    zero(sp.rem(lam**6+27, z**2+z+1, z))
    print("Principal parts, point recovery and degree-three endomorphism verified")


def moving():
    x0, a, h, c, u, v, w = sp.symbols("x0 a h c u v w")
    b = (a-x0)/h
    zero(x0+c*h-a-h*(c-b))
    zero(x0+c*h-a-(x0-a)*(1-c/b))
    for i in range(1, 17):
        expr = w/(u**i*v)
        zero(expr.subs(w, u*w)-w/(u**(i-1)*v))
        zero(expr.subs(u, w*u)-1/(w**(i-1)*u**i*v))
    print("Additive mark and both local blowup ratios verified")


def rank5(columns):
    return sp.polys.matrices.DomainMatrix.from_Matrix(
        sp.Matrix.hstack(*columns)).convert_to(sp.GF(5)).rank()


def special():
    p, q = sp.symbols("p q")
    delta = 12*p**3+81*q**2
    t0 = -12*p**3/delta
    j0 = p**2*q/delta
    zero(t0.diff(q)/j0-1944*p/delta)
    P = p+9*q**2/p**2
    G = 1+6*q**2/p**3
    t = -12*P**3/delta
    j = P**2*q*G/delta
    zero(delta-12*P**3+243*q**2*G**2)
    zero(t+(t0+4)**3/(27*t0**2))
    zero(t.diff(q)/j+3*t0.diff(q)/j0)
    for value, coeff, power in [(t0, j0, 81), (t, j, -243)]:
        zero(delta*value**4*(1+value)**3-12**4*power**3*coeff**6)
    # p may be scaled to one on the geometric q-line.
    for value, n in [(t0, 2), (t, 6)]:
        num, den = sp.fraction(sp.cancel(value.subs(p, 1)))
        a, b = (sp.Poly(poly, q, modulus=5) for poly in (num, den))
        assert sp.gcd(a, b).degree() == 0
        assert max(a.degree(), b.degree()) == n
        assert a.diff()*b-a*b.diff() != a*0
        assert gcd(n, 5) == 1
    scalar = [2*4 % 5, 6*pow(-3, -1, 5)*4 % 5]
    assert scalar == [3, 2]
    # Orders at q=infinity, q=0 and either root of delta.
    assert [ceil6(d)-ceil6(d-m*f) for d, m, f in
            [(-2, 2, 2), (0, 3, 2), (1, 1, 1)]] == [1, 1, 1]
    one, u, v = [sp.eye(3)[:, i] for i in range(3)]
    for g in range(1, 5):  # g stands for p^3
        z = 12*g*one+81*v
        w0, wm, wi = [one, u], [u, v], [z]
        assert rank5(w0+wm) == rank5(w0+wi) == 3
        assert rank5([u, -12*g*one]) == 2
        f0, fm, fi = 12*g*v, -81*one, 81*one-12*g*v
        assert (f0+fm+fi).is_zero_matrix
        for f, space in ((f0, w0), (fm, wm), (fi, wi)):
            assert all(f.dot(b) == 0 for b in space)
        assert fm.dot(-12*g*one) % 5
    print("Polynomial mark degrees 2, 6 and traces", scalar)
    print("Three subspaces and separating relation verified")


if __name__ == "__main__":
    orders()
    elliptic()
    moving()
    special()
