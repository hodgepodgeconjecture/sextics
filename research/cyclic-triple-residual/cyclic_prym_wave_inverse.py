"""Boundary surfaces, the proper curve family and inverse transfer.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations

import sympy as s
from flint import fmpq, fmpq_mpoly_ctx
from sympy.polys.rings import ring

from cyclic_prym_wave_descent import cubic, disc, prime


def pair_surfaces():
    """Exact bivariate common factors over the rationals."""
    u, x, z = fmpq_mpoly_ctx.get(("u", "x", "z")).gens()
    k = fmpq(5, 7)
    w = z*z-4

    def branch(a):
        d = w-4*k*k*a
        q0 = d*(u**6+x**6+1)+k*k*(1+a*(w+4*k))*x*x*u*u
        q1 = d*k*u+2*a*k*k*(w+2*k)*u*x
        q2 = d*k*x+a*k*k*w
        q3 = -z*d
        return disc(q0, q1, q2, q3)/d

    p = branch(0)
    p1 = p.derivative(0)
    r = p.resultant(p1, 0)
    t = p.resultant(p1.derivative(0), 0)
    assert r.degrees() == (0, 96, 178) and t.degrees() == (0, 120, 176)
    assert r.gcd(t) == z**12*w**42

    # An additional check for the local type at T = 0.
    v = -u*x*(w+2*k)
    g = (-z*v**3+k*x*v*v*w+k*u*v*w*w
         + (u**6+x**6+1)*w**3+k*k*u*u*x*x*w*w)
    b = -3*z*v*v+2*k*x*v*w+k*u*w*w
    assert r.gcd(g.resultant(b, 0)) == (x**6+1)*w**6
    val = fmpq(244, 55)
    assert (2*(w+k*k)-k*x*(w+2*k)).subs({1: val, 2: 1}) == 0
    q = branch(fmpq(-1, 4)).subs({1: val, 2: 1})
    assert q.degrees()[0] == 12 and q.gcd(q.derivative(0)) == 1
    print("Pair surface resultants in (x,z)", r.degrees()[1:], t.degrees()[1:],
          "both gcds and exceptional graph OK")


def fibers():
    """One common specialization suffices by openness."""
    _, u, a = ring("u a", s.GF(prime))
    k = 5*pow(7, -1, prime)
    p, d, _ = cubic(u, a, 1, 3, k)
    assert p.degrees() == (12, 3)
    da = d.evaluate(0, 0)
    delta = p.discriminant()
    residual = delta.exquo(da**15)
    assert residual.degree() == 51 and int(delta.LC) == 403
    assert residual.gcd(da) == 1
    seq = p.subresultants(p.diff(0))
    assert [g.degree() for g in seq[-3:]] == [2, 1, 0]
    minor = seq[-2].diff(0).evaluate(0, 0)
    assert minor.degree() == 63 and residual.gcd(minor) == 1
    # The coefficient a^3 also has 12 simple roots by deg(delta) = 66.
    sextic = p.evaluate(1, 5*49*pow(100, -1, prime))
    assert sextic.degree() == 6 and int(sextic.discriminant()) == 902
    print("Residual discriminant and first subresultant degrees",
          residual.degree(), minor.degree(), "coprime modulo", prime)


def shapes():
    x, z, a = s.symbols("x z a")
    k = s.Rational(5, 7)
    w, n = z*z-4, x**6+1
    d = w-4*a*k*k
    c = s.Matrix([k*x*d+a*k*k*w, k*d+2*a*k*k*(w+2*k)*x,
                  k*k*(1+a*(w+4*k))*x*x])
    variables = [x, z, a]
    ex, ez = s.diag(2, 3, 4), s.diag(2, 1, 0)
    mat = c.jacobian(variables)*d-c*s.Matrix([d]).jacobian(variables)
    mat[:, 0] = mat[:, 0]*n-ex*c*x**5*d
    mat[:, 1] = mat[:, 1]*3*z-ez*c*d
    det = s.cancel(mat.det()/d**3)
    assert s.Poly(det, a, x, z, domain=s.QQ).degree(a) == 1
    pt = {x: 1, z: 3}
    for v, v1 in combinations([d, *c, det], 2):
        p, q = (s.Poly(f.subs(pt), a) for f in (v, v1))
        assert p.degree() == q.degree() == 1 and p.resultant(q) != 0
    jac = mat.subs(pt)
    jac[2, :] = (s.Matrix([det]).jacobian(variables)*s.diag(n, 3*z, 1)).subs(pt)
    crit = -det.subs(pt).coeff(a, 0)/det.subs(pt).coeff(a, 1)
    assert det.subs(pt).subs(a, crit) == 0
    assert jac.subs(a, crit).det() != 0
    inf = c.diff(a)/d.diff(a)
    tan = inf.jacobian([x, z])
    tan[:, 0] = n*tan[:, 0]-ex*inf*x**5
    tan[:, 1] = 3*z*tan[:, 1]-ez*inf
    assert tan[:2, :].subs(pt).det() != 0
    print("Shape map rank two on critical graph and at infinity")

    v, A, B, C, r = s.symbols("v A B C r")
    h = -r**3+A*r**2+B*v*r+v**6+C*v*v+1
    f = s.Poly(s.discriminant(h, r), v)
    assert f.all_coeffs() == [
        -27, 0, 0, 0, -54*C, -18*A*B, -4*A**3-54, 0, -27*C**2,
        4*B**3-18*A*B*C, A**2*B**2-4*A**3*C-54*C, -18*A*B, -4*A**3-27]


def incidence():
    pairs = list(combinations(range(4), 2))
    m = s.Matrix([[int(i in a) for i in range(4)] for a in pairs])
    tau = s.Matrix([[int(set(a).isdisjoint(b)) for b in pairs] for a in pairs])
    anti = (s.eye(6)-tau)/2
    assert m.T*anti*m == 2*s.eye(4)-s.ones(4)/2
    full = s.kronecker_product(m.T*anti*m, s.ones(3))
    assert full**2 == 6*full and full.rank() == 3
    print("Reverse incidence on the twelve sheets OK")


if __name__ == "__main__":
    incidence()
    fibers()
    shapes()
    pair_surfaces()
