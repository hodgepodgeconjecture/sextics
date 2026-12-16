"""Cubic-frame product and compact trace checks.

The finite witness comes by changing basis in the fixed-cubic-frame seed.
Requires SymPy. Prepared with OpenAI Codex assistance.
"""

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


def elliptic_identities():
    t, T = sp.symbols("t T")

    def deriv(f):
        return sp.diff(f, t) + t**2 * sp.diff(f, T) / T**2

    def check(f):
        n, d = sp.cancel(f).as_numer_denom()
        assert sp.rem(n, T**3-1-t**3, T) == 0
        assert sp.rem(d, T**3-1-t**3, T) != 0

    check(deriv(t/T)-1/T**4)
    check(deriv(-1/T)-t**2/T**4)
    check(deriv(t**2/T)-t/T-t/T**4)
    check(deriv(t/T**2)-(1-t**3)/T**5)
    check(deriv(-1/(2*T**2))-t**2/T**5)
    check(deriv(t**2/(2*T**2))-t/T**5)
    check((1+t**3)/T**5-1/T**2)
    U = 1/(T-t)
    V = (T+t)/(T-t)
    check(-3*V**2-1+4*U**3)
    check(deriv(U)/V-1/T**2)
    check(U/T**2+t/T**4-deriv(t+T+t**2/T))
    print("elliptic reduction, including cubic multipliers, verified")


def frame_seed():
    p = 13
    k = 5*pow(7, -1, p) % p
    t = sp.symbols("t")
    coords = sp.symbols("u v x y w")
    u, v, x, y, w = coords
    L = k*(u**3 + u*y*w + v*x*y)
    M = sum(a**6 for a in coords)+k*(u**3*v*x*y + u**2*x*y*w**2 + u*v*y**3*w)
    Z = 9*(1+t**3)
    F = Z**2+Z*L+M
    h = sp.Matrix([12, 1, 8, 3, 10])+t*sp.Matrix([7, 2, 11, 12, 10])
    line = dict(zip(coords, h))

    def poly(f):
        return sp.Poly(f.subs(line), t, modulus=p)

    def mod(f):
        return poly(f).as_expr()

    def vec(f):
        ff = poly(f)
        assert ff.is_zero or ff.degree() <= 6
        return sp.Matrix([int(ff.nth(i)) for i in range(7)])

    # The old chart has Z0 = S^3+9 S^2 R+4 S R^2+10 R^3.
    S, R = 1+2*t, 3-t
    assert mod(S**3+9*S**2*R+4*S*R**2+10*R**3-Z) == 0
    old = sp.Matrix([S+8*R, S, 4*S+10*R, R, 2*S+7*R])
    assert all(mod(a) == 0 for a in h-old)
    assert mod(F) == 0
    assert mod(v*h[3].diff(t)-y*h[1].diff(t)) != 0
    C = poly(2*Z+L)
    assert C.degree() == 3 and C.is_sqf and C.gcd(poly(Z)).degree() == 0
    jac = sp.Matrix.hstack(*(vec(b*F.diff(i)) for i in coords for b in [1, t]))
    minor = jac[:, :7]
    assert int(minor.det()) % p == 11
    V = (-minor.inv_mod(p)*jac[:, 7:]).col_join(sp.eye(3))
    V = V.applyfunc(lambda a: int(a) % p)
    assert all(int(a) % p == 0 for a in jac*V)
    W = V[::2, :]+t*V[1::2, :]

    def determinant(a, b):
        return mod(sp.Matrix.hstack(a, b, W).det(method="domain-ge"))

    D = determinant(h, h.diff(t))
    assert mod(D-4*C.as_expr()) == 0
    for i, e in enumerate(coords):
        col = sp.eye(5)[:, i]
        Q = determinant(h, col)
        Qt = determinant(h.diff(t), col)
        assert mod(3*Z*Qt-Z.diff(t)*Q-4*F.diff(e)) == 0
    assert int(poly(v*x).nth(1)) % p == 1
    print("modulo 13, minor 11, C", C.as_expr(), "D", D, "tau 4, middle vx 1")

    # Normalize v=1, y=q and evaluate at q=0.
    def ev(expr):
        return int(expr.subs(t, t0)) % p

    t0 = (-int(h[3].subs(t, 0))*pow(int(h[3].diff(t)), -1, p)) % p
    v0 = ev(h[1])
    inv_v = pow(v0, -1, p)
    K, xi, L0 = [ev(h[i])*inv_v % p for i in (0, 2, 4)]
    z = ev(Z)*inv_v**3 % p
    assert (K, xi, L0, z) == (1, 4, 2, 1)
    assert (2*z+k*K**3) % p
    J = sp.zeros(3)
    for j in range(3):
        dt = -ev(W[3, j])*pow(int(h[3].diff(t)), -1, p)
        dh = (W[:, j]+dt*h.diff(t)).applyfunc(ev)
        J[0, j] = inv_v*(dh[0]-K*dh[1]) % p
        J[1, j] = inv_v*(dh[4]-L0*dh[1]) % p
        J[2, j] = (inv_v**3*ev(Z.diff(t))*dt-3*z*inv_v*dh[1]) % p
    print("normalized endpoint Jacobian", int(J.det()) % p)
    assert int(J.det()) % p == 12


def source_normalization():
    t, a, b, c, d = sp.symbols("t a b c d")
    zero(sp.diff((c+d*t)/(a+b*t), t)*(a+b*t)**2-(a*d-b*c))
    K, L, z, k, s, xi = sp.symbols("K L z k s xi")
    P = z**2+k*K**3*z+K**6+1+xi**6+L**6-s*K**3*xi**3
    J = 1/(6*xi**5-3*s*K**3*xi**2)
    zero(-P.diff(z)/P.diff(xi)+(2*z+k*K**3)*J)
    q0, q1, q2 = sp.symbols("q0 q1 q2")
    g = q0+q1*t+q2*t**2
    Z = 9*(1+t**3)
    r = sp.rem(g*sp.invert(Z.diff(t), Z, t)**2, Z, t)
    # Sum of r at the three roots is three times its constant coefficient.
    zero(3*r.coeff(t, 0)+q1/(3*9**2))
    print("endpoint density, differential scaling and residue sum verified")


if __name__ == "__main__":
    elliptic_identities()
    frame_seed()
    source_normalization()
