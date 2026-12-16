"""A pencil of elliptic curves and a cubic for the lifts. See cyclic-twisted-sections.md."""
from itertools import product
from math import gcd

import sympy as sp

from small_denominator_bound import polynomial, source

k = sp.Rational(5, 7)


def check_chart():
    t, r, p, q, w, c, z = sp.symbols('t r p q w c z')
    assert source == (3, 0, 0, 3, 0, 0)
    chart = [1, r*w**2, t, p/w, q/w, w]

    def instance(point):
        return sum(a*sp.prod(x**n for x, n in zip(point, powers))/7
                   for powers, a in polynomial.items())

    A = 1+t**6+k*(t**3+p*q+t**3*q)
    B = k*((1+t**3)*p*q+q**3)
    F = A+r*B+r**6*z**2+z+(p**6+q**6)/z
    assert sp.cancel(instance(chart)-F.subs(z, w**6)) == 0
    L, M = c*(p**3+sp.I*q**3), (p**3-sp.I*q**3)/c
    assert sp.cancel(F.subs(z, -L)-(A+r*B+r**6*L**2-L-M)) == 0
    J = sp.Matrix(chart[1:]).jacobian([r, t, p, q, w])
    assert J.det() == 1
    assert sp.cancel(chart[3]**3 * w/(6*c)-p**3/(6*c*w**2)) == 0

    u, eta, x, y, U = sp.symbols('u eta x y U')
    C = (1+t**6+eta**6+k*t**3)*U**3
    C += k*(eta*(1+t**3)*x*y+t**3*y*w)*U**2
    C += k*(x*y*w**2+eta*y**3*w)*U + x**6+y**6+w**6
    assert sp.expand(instance([u, eta*u, t*u, x, y, w])-C.subs(U, u**2)) == 0
    assert sp.expand(x**6+y**6+w**6 -
                     (w**3+c*(x**3+sp.I*y**3))*(w**3+(x**3-sp.I*y**3)/c)
                     + w**3*(c*(x**3+sp.I*y**3)+(x**3-sp.I*y**3)/c)) == 0
    a, b, d, m = sp.symbols('a b d m')
    moving = (a**6+b**6+d**6+k*a**3*d**3)*m**6
    moving += k*(b*(a**3+d**3)*x*y+a*d**3*y*w)*m**4
    moving += k*(a**2*x*y*w**2+a*b*y**3*w)*m**2 + x**6+y**6+w**6
    assert sp.expand(instance([m*a, m*b, m*d, x, y, w])-moving) == 0
    print("Fixed chart, volume factor and both cubics verified.")


def tangent():
    a, b, h, s, t, p, q, e = sp.symbols('a b h s t p q e')
    # Set alpha=-beta*e^3 so that O=[1:e:0]. Here b=beta, a=s_2, h=s_3.
    lam = a/(3*b*e)
    D = 1+t**6+s*t**3
    F = -b*e**3*p**3+b*q**3-a*p*q-h*t**3*q-D
    line = F.subs(q, e*p+lam)
    assert sp.cancel(line-(-h*t**3*e*p+b*lam**3-h*t**3*lam-D)) == 0
    assert sp.cancel(line.subs(p, (b*lam**3-h*t**3*lam-D)/(h*t**3*e))) == 0
    print("The residual point of the tangent at infinity is an explicit section.")


def point_counts():
    # An independent good-reduction witness on the exact coefficients.
    n, i, c = 37, 6, 2
    ci = pow(c, -1, n)
    a, b = (c+ci) % n, i*(c-ci) % n
    h = 5*pow(7, -1, n) % n
    assert (i*i+1) % n == 0 and (a, b) == (21, 9)
    roots = [v for v in range(n) if (a+b*v**3) % n == 0]
    assert roots == [7, 33, 34]
    x = sp.Symbol('x')
    y = 3*a*pow(h, -1, n)*x**2
    counts = []
    for t in [0, 1]:
        def f(U, V):
            return a*U**3+b*V**3-h*U*V-h*t**3*V-1-t**6-h*t**3

        eq = sp.Poly(f(x, y), x, modulus=n)
        dy = sp.Poly(3*b*y**2-h*x-h*t**3, x, modulus=n)
        assert eq.gcd(dy).degree() == 0
        counts.append(len(roots)+sum(f(U, V) % n == 0 for U, V in product(range(n), repeat=2)))
    assert counts == [33, 40] and gcd(*counts) == 1
    print("Smooth fibers at 0 and 1 modulo 37, with 33 and 40 points.")


if __name__ == '__main__':
    check_chart()
    tangent()
    point_counts()
