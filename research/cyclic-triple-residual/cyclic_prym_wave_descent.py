"""The pair surface, its two projections and the character transfer.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations

import sympy as s
from sympy.polys.rings import ring

from cyclic_prym_wave_system import prime, columns, exact


def disc(a, b, c, d):
    """Cubic coefficients in ascending degree."""
    return b*b*c*c-4*a*c**3-4*d*b**3-27*a*a*d*d+18*a*b*c*d


def cubic(v, a, x, z, k):
    w = z*z-4
    d = w-4*k*k*a
    q0 = d*(v**6+x**6+1)+k*k*(1+a*(w+4*k))*x*x*v*v
    q1 = d*k*v+2*a*k*k*(w+2*k)*v*x
    q2 = d*k*x+a*k*k*w
    q3 = -z*d
    p = disc(q0, q1, q2, q3).exquo(d)
    return p, d, (q0, q1, q2, q3)


def homogeneous_checks():
    r, g, b, t, l, d, h, w, k, a = s.symbols("r g b t l d h w k a")
    f = disc(g, b, t, l)
    assert s.expand(s.discriminant(f, t)-16*l*(b**3-27*g**2*l)**3) == 0
    q = l*r**3+(h+a*w*k*k/d)*r**2+b*r+g
    assert s.cancel(s.discriminant(d*q, r)/d
                    -d**3*f.subs(t, h+a*w*k*k/d)) == 0
    assert s.expand(s.Matrix([[k*k*w-4*k*k*h, w*h],
                             [-4*k*k, w]]).det()-k*k*w*w) == 0
    v, z, x = s.symbols("v z x")
    t0 = -v*x*(1+2*k/w)
    c = -z*r**3+k*x*r*r+k*v*r+v**6+x**6+1+k*k*v*v*x*x/w
    d0 = w-4*k*k*a
    orig = (d0*(v**6+x**6+1-z*r**3+k*x*r**2+k*v*r)
            + k*k*((v*x)**2+a*(w*(r+v*x)**2+4*k*v*x*(r+v*x))))
    assert s.cancel(orig-d0*c-a*w*k*k*(r-t0)**2) == 0

    # Weighted initial part at infinity, weight two on D and one on 1/v.
    domain, v, a, x, z = ring("v a x z", s.QQ)
    k = s.QQ(5, 7)
    w = z*z-4
    p, d, _ = cubic(v, a, x, z, k)

    def coeff(j):
        return domain.from_dict({(0, i, u, r): c for (e, i, u, r), c in p.items()
                                 if e == j})

    assert p.degree(v) == 12 and p.degree(a) == 3
    assert coeff(12) == -27*z*z*d**3
    assert not any(coeff(i) for i in (9, 10, 11))
    assert not coeff(8) % (d*d) and not coeff(7) % d
    assert coeff(6).compose(a, w/(4*k*k)) == -4*(w*w/4)**3
    print("Cubic discriminant and initial part at infinity OK")


def surface():
    ring0, v, a = ring("v a", s.GF(prime))
    k = (5*pow(7, -1, prime)) % prime
    x, z = 1, 3
    p, d, (q0, q1, q2, q3) = cubic(v, a, x, z, k)
    w = z*z-4
    t = -v*x*(1+2*k*pow(w, -1, prime))
    g = (-z*t**3+k*x*t**2+k*v*t+v**6+x**6+1
         + k*k*v*v*x*x*pow(w, -1, prime))
    b = -3*z*t*t+2*k*x*t+k*v
    h = (b**3+27*z*g*g).evaluate(a, 0)
    derivatives = [p]
    for _ in range(3):
        derivatives.append(derivatives[-1].diff(a))
    p0, p1, p2, p3 = [g.evaluate(a, 0) for g in derivatives]
    p2 *= pow(2, -1, prime)
    p3 *= pow(6, -1, prime)
    assert disc(p0, p1, p2, p3) == -16*z*(k*k*w*w)**6*h**3
    assert h.gcd(p2*p2-3*p1*p3).degree() == 0
    product = h*p0*(64*p0-16*p1+4*p2-p3)*p3
    assert product.degree() == 48 and product.gcd(product.diff(0)).degree() == 0
    print("Four degree-twelve polynomials, squarefree product of degree", product.degree())

    i = q2*q2-3*q3*q1
    j = 2*q2**3-9*q2*q3*q1+27*q3*q3*q0
    ell = i*(2*i*j.diff(v)-3*i.diff(v)*j)
    f = p.evaluate(a, 1)
    assert f.degree() == 12 and f.gcd(f.diff(0)).degree() == 0
    cols = exact(f, 8)
    num = ring0.one
    for m in range(9):
        cols.append(num.evaluate(a, 1)*f**(8-m))
        num = 6*num.diff(a)*p-(6*m+1)*num*p.diff(a)
    cols.append(ell.evaluate(a, 1)*f**7)
    mat = columns(cols, 8)
    assert int(mat.det()) == 488
    print("Eight derivatives in a, determinant modulo 1009", mat.det())


def trace():
    g, d, A, a, w, D, e, ell, p, k, s0 = s.symbols("g d A a w D e ell p k s")
    U = -ell**2*A*a*w/D
    V = ell**2*(1+4*a)*w/(4*D)
    delta = d**6*p/(g**4*D**3)
    dp = ell**2*A*w**2/D**2
    W6 = a**4*(1+4*a)**5*p
    y6 = U**2*V*delta**5
    q6 = (d*e**2*ell*dp/(2*g*s0*U*V*delta))**6*y6*W6
    assert s.cancel(q6.subs(s0**6, w**3).subs(e**12, (g/A)**2)) == 16
    rho, r, T, J, h0 = s.symbols("rho r T J h0")
    y0 = rho*U*delta*r*(U+h0)*e/(T*J)
    W = (g*s0/(d*e**2))*2*U*V*delta/(ell*y0*dp)
    expected = 2*g*A*s0*T*J*V/(rho*k*d**2*dp*r*(U+h0))
    ratio = s.cancel((W/expected).subs(ell, k*d*e**3/g))
    assert s.cancel(ratio*e**6-g/A) == 0
    pairs = list(combinations(range(4), 2))
    m = s.Matrix([[int(i in a) for i in range(4)] for a in pairs])
    tau = s.Matrix([[int(set(a).isdisjoint(b)) for b in pairs] for a in pairs])
    anti = (s.eye(6)-tau)/2
    assert 3*anti*m*m.T*anti == 3*(s.eye(6)-tau)
    print("Sixth-root normalization and anti-invariant incidence OK")


if __name__ == "__main__":
    homogeneous_checks()
    surface()
    trace()
