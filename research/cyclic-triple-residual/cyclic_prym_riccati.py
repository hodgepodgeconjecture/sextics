"""Identities and coefficient directions for the moving-point Riccati test.

Run with assertions enabled. Prepared with OpenAI Codex assistance.
"""

from collections import Counter

import sympy as sp

from small_denominator_bound import monomials, weight


b, m, n, p, t, R = sp.symbols("b m n p t R")
a = b, m, n
B0 = 36*n-1
R0 = 2*n*(27*n-1)
mu = 5*b/6+2*m/3+sp.Rational(1, 24)


def P(x):
    return 4*x**2+B0*x-15*n


def D(x):
    return x**2-4*x**3-4*n+18*n*x-27*n**2


def f(x):
    return (x-b)**5*(x-m)**4*D(x)


def check(expr):
    assert sp.cancel(expr) == 0


def deriv(expr, fields, axes=a):
    return sum(expr.diff(x)*v for x, v in zip(axes, fields))


def div(fields, axes=a):
    return sum(v.diff(x) for x, v in zip(axes, fields))


def data(Z, Q):
    U, V, L = Z
    v0 = (Q*P(b)/4+2*(1-3*b)*L-b*U,
          Q*P(m)/4+2*(1-3*m)*L-m*V,
          Q*R0/4-9*n*L)
    A = Q*P(p)/4+2*(1-3*p)*L
    return v0, A


def identities():
    Z = sp.symbols("U V L")
    Q, S, M, Vt, Zt = sp.symbols("Q S M Vt Zt")
    v0, A = data(Z, Q)
    a1 = A.diff(p).subs(p, 0)
    fields = [x+p*z for x, z in zip(v0, Z)]
    def xi(g):
        return deriv(g, fields)+A*g.diff(p)
    for h in [p-b, p-m, D(p)]:
        assert sp.cancel(xi(h)/h).is_polynomial(p)
    logarithm = 2*a1+Q*mu-deriv(mu, Z)+2*Q*p
    check(xi(f(p))/f(p)-6*logarithm)
    # div(v0) from M and div(Z) from S
    dv = M+a1+Q*mu-deriv(mu, Z)
    dz = S+Q
    density = dv+p*dz+A.diff(p)-logarithm
    check(density-M-p*dz)
    errors = [Zt-a1+M-(Q-S)*t, Vt-A.subs(p, 0)-M*t-S*t**2]
    check((density-S*(p-t))*(p-t)-A+Vt+p*Zt-p*errors[0]-errors[1])
    check(Vt+t*Zt-A.subs(p, t)-errors[1]-t*errors[0])
    check(dv+t*dz+Zt-logarithm.subs(p, t)-errors[0])
    print("branch tangency, divergence, Riccati and residue equations verified")


def transverse():
    axes = R, m, n
    a0, a1, a2, v, l, s = [sp.Function(name)(m, n)
                            for name in ["a0", "a1", "a2", "v", "l", "s"]]
    h = a0+R*a1+R**2*a2
    Z = h, v, l
    Q = div(Z, axes)+h/R-s
    b0 = m-R**2
    V, A = data((v-2*R*h, v, l), Q)
    VR = sp.expand((V[1]-V[0]).subs(b, b0)/(2*R))
    check(VR-Q*R*(4*m-2*R**2+B0/2)/4+b0*h+R*(v/2+3*l))
    V = VR, V[1], V[2]
    a_1 = A.diff(p).subs(p, 0)
    mr = mu.subs(b, b0)
    M = div(V, axes)+VR/R-a_1-Q*mr+deriv(mr, Z, axes)
    def at0(expr):
        return sp.cancel(expr).subs(R, 0)
    check(at0(Q*R)-a0)
    check(at0(VR)-B0*a0/8)
    check(at0(V[1]*R)-a0*P(m)/4)
    check(at0(V[2]*R)-a0*R0/4)
    Wh = P(m)*a0.diff(m)+R0*a0.diff(n)
    check(at0(4*R*(M-a_1))-Wh-(2*m+90*n-sp.Rational(5, 3))*a0)
    check((A.subs(p, t)-a_1*t).expand()-Q*(4*t**2-15*n)/4-2*l)
    # At zero, t0 solves 4 t0^2 - t0 = 0.
    assert {4*j+sp.Rational(5, 3) for j in sp.solve(P(t).subs(n, 0), t)} == {
        sp.Rational(5, 3), sp.Rational(8, 3)}
    print("transverse leading terms and two nonintegral orders verified")


def other_rows():
    counts = Counter()
    for e in monomials(6):
        if max(e) > 4 or weight(e) != (1, 0, 1):
            continue
        u, _, T, x, y, w = e
        degree = 2*u+3*x+3*y
        assert degree < 28
        i, rem = divmod(degree+w+3, 6)
        assert rem == 0
        counts[i, T] += 1
    assert counts == {(2, 1): 15, (3, 1): 4, (1, 1): 4, (1, 4): 3}
    B = sp.Function("B")(*a)
    def U(j):
        return (j+3*n)/2-2*j*t
    H = (m-t)/R**2
    X = t/R**2
    A = (t**2-3*n)/R**4
    C = (2*t**3-9*t*n+27*n**2)/R**6
    E = 2*b, 2*m, 3*n
    rows = [
        ((B, B, sp.S.Zero), B.diff(b)+B.diff(m), 0,
         (t-b, t-m, 0, 0, -R/2), (t, n, H)),
        ((sp.S.Zero, sp.S.Zero, B), B.diff(n), 0,
         (2-6*b, 2-6*m, t-9*n, 2-6*t, -3*R),
         (H, (1-3*t)/R**2, (2-9*t+27*n)/R**3)),
        (tuple(-B*i for i in E), -deriv(B, E)-5*B, -2*B,
         (U(b), U(m), n*(1-3*t), U(t), R*(sp.Rational(1, 4)-t)),
         (H, A, C)),
    ]
    for Z, S, Q, velocities, first in rows:
        check(div(Z)-S-Q)
        V, Ap = data(Z, Q)
        for x, y, z in zip(V, Z, velocities):
            check(x+t*y-B*z)
        check(Ap.subs(p, t)-B*velocities[3])
        def Y(g):
            return deriv(g, velocities, (b, m, n, t, R))
        check(Y(R**2-m+b).subs(b, m-R**2))
        for g in first:
            check(Y(g))
    check(Y(X)-3*n/(2*R**2))
    check(27*D(t)-4*(1-3*t)**3+(2-9*t+27*n)**2)
    check(R**12*(4*A**3-C**2)-27*n**2*D(t))
    w = sp.sqrt(3)*R*(X**2-A)
    check(w**2-X**3+3*A*X-C)
    check(n-R**3*w/(3*sp.sqrt(3)))
    check(f(t).subs(b, m-R**2)-R**30*(1-H)**5*H**4*(4*A**3-C**2)/(27*n**2))
    print("26 weights, three vector fields and rational and elliptic leaves verified")


if __name__ == "__main__":
    identities()
    transverse()
    other_rows()
