"""Plane motion, cubic incidence and the numerator calculation.

Python 3.10+, SymPy, python-flint, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""
import sympy as sp
from flint import nmod_poly

from cyclic_prym_wave_descent import cubic, disc
from cyclic_prym_wave_targets import R, a, jet, k, labels, u, x, z


def weight(f):
    return max((i+j for (i, _, _, _, j, _) in f), default=-1)


def targets():
    _, D, (o, b, m, l) = cubic(u, a, x, z, k)
    I = m*m-3*l*b
    J = 2*m**3-9*l*m*b+27*l*l*o
    delta = disc(o, b, m, l)
    assert 4*I**3-J**2 == 27*l*l*delta
    assert weight(I) == 2 and weight(J) == 6
    unit = (1, 3, 1, 0, 0, 1)
    assert len(labels) == 26 and unit in labels
    for label in labels:
        f = jet(label)
        assert f.degree(R) <= 2
        O, B, M = [f.coeff_wrt(R, i) for i in range(3)]
        A = 2*m*M-3*l*B
        G = 6*m*m*M-9*l*(m*B+b*M)+27*l*l*O
        assert weight(A) <= 3 and weight(G) <= 5
        if label == unit:
            assert A == 3*z*u**3*D**2 and G == 3*m*A
        # Differentiate the discriminant separately by symmetric differences.
        def val(h):
            return disc(o+h*O, b+h*B, m+h*M, l)
        derivative = 8*(val(1)-val(-1))-(val(2)-val(-2))
        assert 12*(12*I**2*A-2*J*G) == 27*l*l*derivative
    print("All 26 cleared velocity identities and both plane degree bounds")


def geometry(p, X, Z, A):
    def inv(v):
        return pow(v, -1, p)
    k0 = 5*inv(7) % p
    w = Z*Z-4
    d = w-4*k0*k0*A
    assert A*(1+4*A)*Z*w*d*(w+k0*k0) % p
    u0 = nmod_poly([0, 1], p)
    t = -X*u0*(1+2*k0*inv(w))
    g = (X**6+u0**6+1+k0*k0*inv(w)*X**2*u0**2
         + k0*u0*t+k0*X*t*t-Z*t**3)
    b = k0*u0+2*k0*X*t-3*Z*t*t
    c = k0*X-3*Z*t
    l = -Z
    m = c+A*w*k0*k0*inv(d)
    P = disc(g, b, m, l)
    assert g.degree() == 6 and b.degree() == 2 and P.degree() == 12
    assert g.gcd(P) == P.gcd(P.derivative()) == 1
    # At one finite u, the cubic in the free quadratic coefficient.
    U = 1
    s = nmod_poly([0, 1], p)
    F = disc(int(g(U)), int(b(U)), int(c(U))+k0*k0*s, l)
    assert F.degree() == 3 and F.gcd(F.derivative()) == 1
    assert F(-w*inv(4*(w+k0*k0))) and g(U) and b(U)
    print("Generic branch and incidence checks", p, X, Z, A, int(P[0]), int(F[3]))


def local():
    q, d, m, l, B, h = sp.symbols("q d m l B h")
    # q, d, m, l are the Taylor coefficients at the argument R.
    t = sp.symbols("t")
    poly = q+d*t+m*t**2+l*t**3
    H = sp.diff(poly, t)**2-3*poly*sp.diff(poly, t, 2)/2
    J = 2*sp.diff(poly, t)*H-3*poly*sp.diff(H, t)
    assert sp.expand(4*H**3-J**2-27*disc(q, d, m, l)*poly**2) == 0
    f = poly+h*(B+t)**2
    H = sp.diff(f, t)**2-3*f*sp.diff(f, t, 2)/2
    J = (2*sp.diff(f, t)*H-3*f*sp.diff(H, t)).subs(t, 0)
    assert sp.expand(J).coeff(h, 3) == -2*B**3
    assert sp.expand(J.subs(B, 0)).coeff(h, 1) == -9*d*q
    # The vector equation after taking a common denominator.
    D, K, L, P, div, logQ, a0 = sp.symbols("D K L P div logQ a0")
    vP = D*a0+K*P
    vD = L*D
    actual = vP/D-6*P*(div/D-vD/D**2-logQ/(6*D))
    assert sp.cancel(actual-a0+6*P*(div-logQ/6-L-K/6)/D) == 0
    print("Cubic covariants and the divergence identity")


if __name__ == "__main__":
    local()
    targets()
    geometry(1009, 1, 8, 1)
    geometry(1013, 2, 3, 4)
