"""Exact identities for the second-order test on the Fermat graph.
Use unoptimized Python 3 and SymPy. Prepared with OpenAI Codex assistance.
"""
import sympy as s


def zero(f):
    assert s.cancel(f) == 0


def surface():
    p, n, t, z = s.symbols("p n pi z")
    D = p**2-4*p**3-4*n+18*n*p-27*n**2
    X, Y = p/(t**2*z), 3*t**2/z
    U = (p**2-3*t**6)/(t**4*z**2)
    V = (2*p**3-9*t**6*p+27*t**12)/(t**6*z**3)
    N, M = X**3-3*U*X+V, X**2-U
    zero(Y**3-N)
    zero(M-3*t**2/z**2)
    zero(X*N/(3*M**2)-p)
    zero(N**2/(27*M**3)-t**6)
    zero(N/(3*t**2*M**2)-z)
    zero((4*U**3-V**2)*z**6-27*D.subs(n, t**6))
    print("Central surface coordinates and root degrees OK")

    # Check both coefficients using dp, dn on the two-dimensional surface.
    # Multiply differentials by z^5 and reduce z^6 to D.
    f, g = 9*n-p, 2*(1-3*p)
    h = (4*p**2-p-3*n)/n

    def reduce(f):
        return s.cancel(f.subs(n, t**6)).subs(z**6, D.subs(n, t**6))

    for j, (w0, winf) in enumerate(((f, g), (g, h))):
        var = (p, n)[j]
        eta, eta_inf = w0/3, t**2*winf/3
        dx = X.diff(var)-X*D.diff(var)/(6*D)-j*X/(3*n)
        la = reduce((-2*X*dx*z**5+(V+U*X-X**3)*eta_inf)/N)
        zero(reduce(la-eta_inf-2*p*eta/(3*t**4)))
        zero(reduce(j*f/(6*t**5)+3*la/(2*t)
                    +(1-j)*(p**2-3*n)/(3*t**5)))
    print("Lambda and the two expressions for the correction OK")


def conditions():
    X, U, V = s.symbols("X U V")
    N, M = X**3-3*U*X+V, X**2-U
    cols = s.symbols("a0 a1 b0 b1 b2 b3 a2 b4")
    a0, a1, b0, b1, b2, b3, a2, b4 = cols
    A = a0+a1*X+a2*X**2
    B = b0+b1*X+b2*X**2+b3*X**3+b4*X**4
    rows = [b0]
    for P in (N, M):
        Pg = V*P.diff(U)+6*U**2*P.diff(V)
        R = s.rem(B*P.diff(X)-A*Pg, P, X)
        rows.extend(s.expand(R).coeff(X, j) for j in range(s.degree(P, X)))
    J = s.Matrix(rows).jacobian(cols)
    det = s.factor(J[:, :6].det())
    zero(det+27*V*(4*U**3-V**2)**2)
    print("Six conditions, determinant", det)

    expected = {(5, 1): (1, -1), (2, 5): (6, -7),
                (4, 4): (6, -8), (3, 5): (7, -9)}
    for (i, j), (w, v) in expected.items():
        assert (i-6+2*j, -2*(i-6)-3*j) == (w, v)
        print((i, j), "pole bounds at N and M",
              [(t//6, (t+5)//6) for t in (w, v)])


def shapes():
    r, t, C, B, z, p, n = s.symbols("r pi C B z p n")
    K = (r**3+r**2)*t**2*C*B+r*t**3*B**3
    d = s.expand(K**2)
    w = d.coeff(r, 4).coeff(t, 4)
    zero(w-C**2*B**2)
    # The coefficient in -mu multiplying d r in the chosen character.
    pole = r**4*t**4*w*(p**2-3*n)/(36*t**7*z**5)
    assert (4+1) % 6 == 5 and (4-7+10) % 6 == 1
    zero(t**3*pole-r**4*(C*B)**2*(p**2-3*n)/(36*z**5))
    ang = C*w.diff(C)-C**6/B**5*w.diff(B)
    zero(ang-2*C**2*(B**6-C**6)/B**4)
    # Check the actual pullback characters including dr and z^(-5).
    powers = [a for a in s.Poly(d, r, t, C, B).monoms()
              if tuple(h % 6 for h in (a[0]+1, a[1]-7+10, a[2], a[3]))
              == (5, 1, 2, 2)]
    assert powers == [(4, 4, 2, 2)]
    shifts = [tuple((a-b) % 6 for a, b in zip((5, 1, 2, 2), m))
              for m in s.Poly(K, r, t, C, B).monoms()]
    assert shifts == [(2, 5, 1, 1), (3, 5, 1, 1), (4, 4, 2, 5)]

    def dc(h):
        return h.diff(C)-C**5*h.diff(B)/B**5

    R = -K/(6*r**5)
    zero(-K*dc(R)/(6*t**2)-dc(K**2/(72*t**2*r**5)))
    print("Mixed cancellation, cubic pole and all three shifts", shifts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    surface()
    conditions()
    shapes()
