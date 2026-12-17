"""An explicit collision in the descended wave equation.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
from math import comb, prod, factorial

import sympy as s
from sympy.polys.rings import ring

import cyclic_prym_wave as wave
from cyclic_prym_wave_system import prime, columns, exact, mod


def root_sum():
    g, r, y = s.symbols("g r y")
    # Trace of y/(g-y*r) for y^6 = 1, with both differential components.
    q = s.Poly(y**6-1, y)
    unit = s.invert(s.Poly(g-r*y, y), q)
    for j, expected in [(1, 6*r**5), (2, 6*g*r**4)]:
        pol = (unit*s.Poly(y**j, y)) % q
        assert s.cancel(6*pol.nth(0)*(g**6-r**6)-expected) == 0
    lam, t = s.symbols("lam t")
    # Exactness of the derivative of the second logarithmic factor.
    for h in (g, r):
        f = g-t*lam*r
        assert s.cancel((f.diff(h)/f).diff(t)-(f.diff(t)/f).diff(h)) == 0


def point():
    x, z, a = s.symbols("x z a")
    k = s.Rational(5, 7)
    w, n = z*z-4, x**6+1
    d = w-4*k*k*a
    c = s.Matrix([k*x+a*k*k*w/d, k+2*a*k*k*(w+2*k)*x/d,
                  k*k*(1+a*(w+4*k))*x*x/d])
    jac = c.jacobian([x, z, a])
    jac[:, 0] -= s.diag(2, 3, 4)*c*x**5/n
    jac[:, 1] -= s.diag(2, 1, 0)*c/(3*z)
    at = {x: 6, z: 8, a: 2}
    scaled = jac.subs(at).det()
    assert scaled == s.Rational(52528155364875, 11757218458258)
    assert mod(scaled) == 339 and mod(d.subs(at)) == 859
    m, cap = 114, 2
    assert (m**6-1-6**6) % prime == 0 and cap**3 == 8
    A, B, C = [mod(t/r) for t, r in zip(c.subs(at), [m*m*cap*cap, m**3*cap, m**4])]
    assert (A, B, C) == (182, 889, 760)
    print("Scaled Jacobian, D and three shape entries", mod(scaled), 859, A, B, C)
    return A, B, C


def slice(A, B, C):
    _, v = ring("v", s.GF(prime))
    u = v**6+C*v**2+1
    p = A*A*(B*v)**2+4*(B*v)**3-4*A**3*u-27*u**2-18*A*B*v*u
    p1 = (-4*A**3-54*u-18*A*B*v)*v**2
    p2 = -27*v**4
    i, j = A*A+3*B*v, 2*A**3+9*A*B*v+27*u
    h = i*(2*i*j.diff(v)-3*i.diff(v)*j)
    assert p.gcd(p.diff(v)).degree() == 0
    assert p(340) == 0 and int(p.diff(v)(340)) == 756
    assert int((p.diff(v)+p1)(340)) == 536
    roots = [a for a in range(prime) if pow(a, 6, prime) == 1]
    assert len(roots) == 6
    other = []
    for e in roots:
        t = e*(pow(e, -4, prime)*C+340-C) % prime
        if e != 1:
            other.append((t, int(p(t))))
        for q in roots:
            if pow(q, 3, prime) != 1:
                continue
            same = (pow(e*e*q*q, -1, prime) == 1 and pow(e**3*q, -1, prime) == 1)
            assert same == (e == q == 1)
    assert all(y for t, y in other)
    print("Other position and discriminant pairs", other)

    cols = exact(p, 8)
    for k in range(9):
        jet = sum(p**b*p1**(k-2*b)*p2**b*6**b*(factorial(k)//factorial(k-b))
                  *comb(k-b, b)*prod(-1-6*l for l in range(k-b))
                  for b in range(1+k//2))
        cols.append(jet*p**(8-k))
    cols.append(h*p**7)
    det = int(columns(cols, 8).det())
    assert det == 146
    print("Collision derivatives and slice determinant", 756, 536, det)


def scaling():
    # Each power of the two rescaling roots must be a multiple of 6 and 3.
    for i, j, k, l in wave.p:
        assert (2*i+3*j+4*k+l) % 6 == (2*i+j) % 3 == 0
    # Compare the primitive sixth-root scaling and the product m*psi.
    for i, j, k, l in wave.I:
        assert (2*i+3*j+4*k+l-4) % 6 == (2*i+j-4) % 3 == 0
    for i, j, k, l in wave.J:
        assert (2*i+3*j+4*k+l) % 6 == (2*i+j) % 3 == 0
    print("Root sum and scales OK")


if __name__ == "__main__":
    root_sum()
    scaling()
    slice(*point())
