"""Discriminant periods, the nine derivatives and two wave tests.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache
from itertools import combinations_with_replacement

import sympy as s
from sympy.polys.rings import ring


def normalization():
    x, z, a, v, R = s.symbols("x z a v R")
    k = s.Rational(5, 7)
    w, n = z*z-4, x**6+1
    D = w-4*k**2*a
    Q = (D*(v**6+x**6+1-z*R**3+k*R**2*x+k*R*v)
         + k**2*((v*x)**2+a*(w*(R+v*x)**2+4*k*v*x*(R+v*x))))
    c = s.Matrix([k*x+a*k**2*w/D, k+2*a*k**2*(w+2*k)*x/D,
                  k**2*(1+a*(w+4*k))*x**2/D])
    assert s.cancel(Q/D-(n+v**6-z*R**3+c[0]*R**2+c[1]*R*v+c[2]*v**2)) == 0
    # After taking n^(-1/3) z^(-2/3), n^(-1/2) z^(-1/3), n^(-2/3)
    # out of the three rows of the Jacobian.
    m = c.jacobian([x, z, a])
    m[:, 0] -= s.diag(2, 3, 4)*c*x**5/n
    m[:, 1] -= s.diag(2, 1, 0)*c/(3*z)
    assert m.subs({x: 1, z: 3, a: 1}).det() == s.Rational(20250, 1195061)
    assert s.cancel(m[0, 2]*m[2, 2]-m[1, 2]**2/4) == 0
    print("Normalized moduli, nonzero Jacobian and characteristic direction OK")


S, A, B, C, v = ring("A,B,C,v", s.ZZ)
e = v**6+C*v**2+1
p = A**2*(B*v)**2+4*(B*v)**3-4*A**3*e-27*e**2-18*A*B*v*e
I = A**2+3*B*v
J = 2*A**3+9*A*B*v+27*e
H = I*(2*I*J.diff(v)-3*I.diff(v)*J)
base = (A, B, C)


@lru_cache(None)
def jet(word):
    """Return 6^m p^m times the logarithmically normalized derivative."""
    if not word:
        return S.one
    g, t = jet(word[:-1]), base[word[-1]]
    return 6*g.diff(t)*p-(6*len(word)-5)*g*p.diff(t)


def at(f, values=(1, 2, 3)):
    for i in [2, 1, 0]:
        f = f.evaluate(i, values[i])
    return f


def basis_matrix(m):
    f = at(p)
    u, = f.ring.gens
    columns = [6*(u**j).diff(u)*f-(6*m-5)*u**j*f.diff(u)
               for j in range(12*m-9)]
    words = [t for j in range(3) for t in combinations_with_replacement(range(3), j)
             if t != (1, 1)]
    columns += [at(jet(t))*f**(m-len(t)) for t in words]
    columns += [at(H)*f**(m-1)]
    assert len(columns) == 12*m+1
    assert max(g.degree() for g in columns) <= 12*m
    return s.Matrix([[g.get((i,), 0) for g in columns] for i in range(12*m+1)])


def period():
    assert 4*I**3-J**2 == 27*p
    assert 27*I*(3*I.diff(v)*p-I*p.diff(v)) == J*H
    assert jet((0, 2)) == jet((1, 1))
    # The three relations on a general binary cubic before scaling.
    T, l, m, n, q = ring("l,m,n,q", s.ZZ)
    g = m*m*n*n-4*l*n**3-4*m**3*q-27*l*l*q*q+18*l*m*n*q

    def hessian(x, y):
        return 7*g.diff(x)*g.diff(y)-6*g*g.diff(x).diff(y)

    assert hessian(m, q) == hessian(n, n)
    assert hessian(m, m) == hessian(l, n)
    assert hessian(m, n) == hessian(l, q)
    assert 3*l*g.diff(l)+2*m*g.diff(m)+n*g.diff(n) == 6*g
    f = s.Poly(at(p).as_expr(), modulus=1009)
    assert f.degree() == 12 and f.is_sqf
    assert s.gcd(f, s.Poly(at(I).as_expr(), *f.gens, modulus=1009)).degree() == 0
    for m, expected in [(2, 475), (3, 341)]:
        matrix = basis_matrix(m)
        det = int(matrix.det(method="domain-ge")) % 1009
        assert det == expected
        print("Order, matrix size, determinant modulo 1009", m, matrix.shape, det)
    # Check the exact infinity-point coefficient in the normalized kernel.
    assert max((v*p.diff(i)).degree(v) for i in base) <= 11
    # A direct cyclic pole check with one arbitrary moving derivative.
    t, z, dt, dp, dT, f0, g, vp = s.symbols("t v dt dp dT f0 g vp")
    # f0=p(t), g=p(v), dp=partial_i p(v), vp=p'(v), dT=d_i(p(t)).
    den = z-t
    move = dt/den**2+(dT/f0-dp/g)/(6*den)
    fixed = dt*(-1/den**2-vp/(6*den*g))
    assert s.cancel(move+fixed-((dT/f0)*g-dp-dt*vp)/(6*den*g)) == 0
    print("Wave identity, elliptic pullback and moving-point identity OK")


def harmonic_test(m):
    """Reduce the u and a factors with gamma^m inserted."""
    a = s.Symbol("a")
    k = s.Rational(5, 7)
    A = 1+k*k*a
    h = a**4*(1+4*a)**5
    p = a*(1+4*a)
    d = s.cancel(p.diff(a)-p*(h*A).diff(a)/(6*h*A))
    g, c = 0, s.Integer(1)
    for j in range(m+1):
        g += c*s.binomial(m, j)*a**(m-j)*((1+2*k*a)**2/(4*A))**j
        c *= (s.Rational(2, 3)-2*j-1)/(2*j+1)
    b = s.cancel((a+1/k**2)*g.diff(a))
    original = b
    t = s.Symbol("t")

    def coeff(q, j):
        return s.expand(s.cancel(q.subs(a, (t-1)/k**2))).coeff(t, j)

    primitive = 0
    for j in list(range(-m, 0))+list(range(m, 1, -1)):
        q = A**(1+j if j < 0 else j-1)
        y = s.cancel(d*q+p*s.diff(q, a))
        c = s.cancel(coeff(b, j)/coeff(y, j))
        b = s.cancel(b-c*y)
        primitive += c*p*q
    assert s.cancel(b+primitive.diff(a)-primitive*(h*A).diff(a)/(6*h*A)-original) == 0
    assert s.Poly(b, a).degree() <= 1
    return [b.subs(a, 0), b.diff(a)]


def moments():
    x, a, r, u = s.symbols("x a r u")
    k = s.Rational(5, 7)
    A, h = 1+k*k*a, a**4*(1+4*a)**5
    E = (400*a*a+1739*a+196)/(a*(1+4*a))
    assert s.cancel(E+150*(1-(a+1/k**2)*(h*A).diff(a)/(6*h*A))) == 0
    for j in range(4):
        q = u**2-1
        v = u*q**(-j)
        diff = v.diff(u)-v*(1/(3*u)+u/q)
        assert s.cancel(diff-((s.Rational(2, 3)-2*j-1)*q-2*j-1)/q**(j+1)) == 0
    n = 1+x**6
    for j in range(2):
        diff = 3*x*x-(s.Rational(5, 6)+j)*x**3*n.diff(x)/n
        assert s.cancel(diff-x**2*(-2-6*j+(5+6*j)/n)) == 0
    assert s.Rational(2, 5)*(1-s.Rational(8, 11)) == s.Rational(6, 55)
    M = s.Matrix([harmonic_test(m) for m in (1, 4)])
    assert M.det() == s.Rational(6697909879, 16420446000)
    print("Reduced harmonic moments", M.tolist(), "determinant", M.det())


if __name__ == "__main__":
    normalization()
    period()
    moments()
