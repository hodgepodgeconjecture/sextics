"""Exact checks for the two finite traces in cyclic-prym-traces.md.

The symbolic identities are over characteristic zero. Good reductions
witness generic open conditions and test the traces by multiplication
matrices, independently of the rational residue calculations.
Prepared with OpenAI Codex assistance.
"""

import sympy as sy


s, p, ell, m, n, y, z, rho = sy.symbols("s p ell m n y z rho")
lam = ell**2/4
b = m-lam
U, V = m-p, p-b
D = p**2-4*p**3-4*n+18*n*p-27*n**2
B = 1+s+p*s**2+n*s**3
H = (p**2-3*n)*s**2+(p-9*n)*s+1-3*p
J = (2*B.diff(s)*H-3*B*H.diff(s)).expand()
M = B+U*s**2
d = n*s**3-s-2
j0, j1 = 9*n-p, 2*(1-3*p)


def zero(expr):
    assert sy.cancel(expr) == 0, sy.factor(expr)


def cubics_and_moments():
    zero(sy.discriminant(B, s)-D)
    zero(H - B.diff(s)**2 + 3*B*(3*n*s+p))
    zero(J**2-4*H**3+27*D*B**2)
    assert sy.degree(J, s) == sy.degree(J, p) == 3

    # For B-roots i, j, k we have D / B'(i)^2 = n^2 (j-k)^2.
    roots = sy.symbols("i j k")
    e1, e2, e3 = sum(roots), sum(roots[i]*roots[i-1] for i in range(3)), sy.prod(roots)
    for power, moment, target in [(1, e1*e2-9*e3, j0), (2, 2*e2**2-6*e1*e3, j1)]:
        zero(sum(roots[i]**power*(roots[i-1]-roots[i-2])**2 for i in range(3))-moment)
        x1, x2, x3 = -p/n, 1/n, -1/n
        val = (x1*x2-9*x3) if power == 1 else (2*x2**2-6*x1*x3)
        zero(n**2*val-target)

    # For H-roots the sum is a divided difference of j0/H_s.
    hs = H.diff(s)
    zero(hs**2-4*(p**2-3*n)*H+3*D)
    zero(s*hs-2*H-s*j0+j1)
    product = sy.resultant(H, hs, p)/s**4
    zero(product - 3*(27*n-1)*d/s**3)
    t = sy.symbols("t")
    linear = j0-j1/s
    det = (j0*linear.subs(p, t)-linear*j0.subs(p, t))/(p-t)
    zero(-3*det/(s**2*product)-2/d)
    print("Cubic covariants and both residue moments OK")


def graphs():
    # Independent placeholders avoid expanding the entire incidence.
    u, B0, H0, J0, D0, Q = sy.symbols("u B0 H0 J0 D0 Q")
    v = lam-u
    G, W = J0+Q*B0, J0+v*Q*B0/lam
    R = B0*G**2+4*u*s**2*H0**3
    delta = B0-v*s**2
    Q0 = rho**3*ell*u*D0**3/(8*y**3)
    zero((Q0**2*v+27*lam*D0).subs(rho**6, -432).subs(y**(-6), 1/(u**2*v*D0**5)))
    zero(sy.expand((R-delta*G**2-lam*s**2*W**2).subs(
        H0**3, (J0**2+27*D0*B0**2)/4)).subs(Q**2, -27*lam*D0/v))

    theta = rho*u*D0*s*H0/(y*G)
    theta2 = -rho**2*u*D0**2*B0/(4*y**2*H0)
    theta3 = -2*Q*u*s*B0/(ell*G)
    zero(theta**2-theta2-rho**2*u*D0**2*R/(4*y**2*H0*G**2))
    zero((theta*theta2-theta3).subs(Q, Q0))
    zero(2*theta3+ell*s-ell*s*W/G)
    zero(theta3**2+ell*s*theta3+B0+u*s**2-delta-lam*s**2*W**2/G**2)
    zero(u+ell*theta3/(2*s)-u*J0/G)
    zero(4*y**2*Q0/(3*rho**2*u*D0**3*ell)-rho/(6*y))

    h = ell*z/(2*s)
    BC = -z**2-ell*s*z-u*s**2
    P = 4*z**2*v*H0**3-27*u*D0*BC**3
    P2 = z**2*v*J0**2+27*D0*s**2*BC**2*(u+h)**2
    zero((P-P2).subs(J0**2, 4*H0**3-27*D0*BC**2))
    h3 = 27*u*D0*BC**3/(4*z**2*v)
    j2 = -27*D0*s**2*BC**2*(u+h)**2/(z**2*v)
    zero(h3/j2+u*BC/(4*s**2*(u+h)**2))
    y3 = -rho**3*D0**3*s*u*BC*(u+h)/(4*z*J0)
    zero(rho**3*D0**3*s**3*h3*(u+h)**3/(z*J0*j2)-y3)
    zero((y3**2).subs(rho**6, -432).subs(J0**(-2), 1/j2)-u**2*v*D0**5)
    Q1 = rho**3*ell*u*D0**3/(8*y3)
    zero(Q1+h*J0/(BC*(u+h)))
    zero(J0+Q1*BC-u*J0/(u+h))
    zero((J0+v*Q1*BC/lam)/(J0+Q1*BC)-(2*z+ell*s)/(ell*s))
    print("Degree-nine and degree-seven graph identities OK")


def derivatives():
    # Partial derivatives at fixed n, ell, m.
    g, w, q = (sy.Function(name)(p) for name in ("G", "W", "Q"))
    R = (B-V*s**2)*g**2+lam*s**2*w**2
    zero(g*R.diff(p)-2*g.diff(p)*R-2*lam*s**2*w*(g*w.diff(p)-w*g.diff(p)))
    G, W = J+q*B, J+V*q*B/lam
    zero(G*W.diff(p)-W*G.diff(p) + U*q*s**2*J/lam
         -B*(q*G+U*(q*J.diff(p)-q.diff(p)*J))/lam)

    zz, B0, J0 = (sy.Function(name)(s) for name in ("z", "B", "J"))
    h = ell*zz/(2*s)
    k = 1/s-zz.diff(s)/zz
    P = zz**2*V*J0**2+27*D*s**2*B0**2*(U+h)**2
    num = (U+h)*(J0*B0.diff(s)-B0*J0.diff(s))+U*B0*J0*k
    zero(J0*P.diff(s)-2*(J0*zz.diff(s)/zz+J0.diff(s))*P
         -54*D*s**2*B0*(U+h)*num)
    zero(J*B.diff(s)-B*J.diff(s)-2*H**2)
    zs = -(ell*z+M.diff(s))/(2*z+ell*s)
    zero((1/s-zs/z)*s*z*(2*z+ell*s)-d-2*(z**2+ell*s*z+M))

    # Connection residual after the proposed H_p = -6N, with r^3 c^3 suppressed.
    f = V*U**2*D**5
    N = 1-3*p
    raw = 9-5*j0*D.diff(n)/(6*D)
    zero(N*(1/V-2/U)-((-6*N).diff(p)+N*f.diff(p)/f)-3*raw)
    zero(6*N.diff(p)-5*N*D.diff(p)/D-3*raw)
    shift = 2*(1/s+B0.diff(s)/B0+h.diff(s)/(U+h))
    zero(B0*(U+h)*(P.diff(s)-shift*P) + 2*zz**2*V*J0*num)
    hh = ell*z/(2*s)
    MC = -z*(z+ell*s)
    ub, vb = MC/s**2, lam-MC/s**2
    zero((ub+hh)/(2*ub*vb*z**2*s**2)+1/(z*MC*(2*z+ell*s)))
    zero(-hh/(2*z**2*lam*MC)-1/(z*MC*(2*z+ell*s))-2/(ell*s*z**2*(2*z+ell*s)))
    print("Implicit derivative identities and trial primitive residual OK")


def trace(element, modulus):
    """Matrix trace on the power basis of a finite polynomial algebra."""
    x = sy.Poly(modulus.gens[0], *modulus.gens, domain=modulus.domain)
    result = 0
    for i in range(modulus.degree()):
        result += int(element.nth(i))
        element = (x*element).rem(modulus)
    return result % modulus.get_modulus()


def witness(prime, L, M0, p0, Y, root, expected):
    # The same specialization tests both directions, with independent points.
    s0, n0, T0 = 1, 1, 5
    z0 = pow(T0, 3, prime)
    base = {ell: L, m: M0, n: n0}
    lam0 = L**2//4
    b0 = M0-lam0
    a, v = M0-p0, p0-b0

    def inv(t):
        return pow(int(t), -1, prime)

    def at(e):
        return int(e.subs(base).subs({p: p0, s: s0})) % prime

    def on_y(e):
        return sy.Poly(e.subs(base).subs(p, p0), s, modulus=prime)

    def on_c(e):
        return sy.Poly(e.subs(base).subs(s, s0), p, modulus=prime)

    disc = at(D)
    assert (root**6+432) % prime == 0
    assert (Y**6-a**2*v*disc**5) % prime == 0
    assert (z0**2+L*s0*z0+at(M)) % prime == 0
    assert (L*n0*(27*n0-1)*at(D.subs(p, b))*at(D.subs(p, m))*a*v*disc*at(d)) % prime
    F_T = 3*T0**2*(2*z0+L*s0)
    assert F_T % prime and s0 % prime

    # Test the forward trace by evaluating ds/dp = -R_p/R_s.
    Q = root**3*L*a*disc**3*inv(8*Y**3) % prime
    Qp = Q*inv(2)*(at(D.diff(p))*inv(disc)-inv(v)) % prime
    assert (Q**2*v+27*lam0*disc) % prime == 0
    G, W = J+Q*B, J+v*inv(lam0)*Q*B
    Gp = J.diff(p)+Qp*B+Q*B.diff(p)
    R = B*G**2+4*U*s**2*H**3
    Rp = B.diff(p)*G**2+2*B*G*Gp-4*s**2*H**3+12*U*s**2*H**2*H.diff(p)
    r = on_y(R)
    assert r.degree() == 9
    for e in (s, B, H, J, G, W):
        assert r.gcd(on_y(e)).degree() == 0
    assert on_y(B).gcd(on_y(s*H)).degree() == 0
    theta = (on_y(root*a*disc*s*H)*on_y(Y*G).invert(r)).rem(r)
    assert (theta**6+on_y(ell*s)*theta**3+on_y(M)).rem(r).is_zero
    FT = 3*theta**2*(2*theta**3+on_y(ell*s))
    ds_dp = (-on_y(Rp)*r.diff().invert(r)).rem(r)
    for g, j in [(sy.Integer(1), j0), (s, j1)]:
        val = (on_y(g)*ds_dp*FT.invert(r)).rem(r)
        assert trace(val, r) == root*inv(6*Y)*at(j) % prime

    val = (theta*ds_dp*FT.invert(r)).rem(r)
    assert trace(val, r) == -L*Y*inv(2*a*v*disc*root) % prime
    assert on_y(H).degree() == 2 and on_y(H).discriminant() % prime

    # Test the reverse trace by evaluating dp/ds = -P_s/P_p.
    zs = -(L*z0+at(M.diff(s)))*inv(2*z0+L*s0) % prime
    h = L*z0*inv(2*s0) % prime
    P = 4*z**2*V*H**3-27*U*D*B**3
    Ps = P.diff(s)+zs*P.diff(z)
    t = on_c(P.subs(z, z0))
    assert t.degree() == 7
    for e in (U, V, D, B, H, J, U+h):
        assert t.gcd(on_c(e)).degree() == 0
    assert on_c(H).gcd(on_c(U*D*B)).degree() == 0
    yy = (on_c(root*D*s*H*(U+h))*on_c(T0*J).invert(t)).rem(t)
    assert (yy**6-on_c(U**2*V*D**5)).rem(t).is_zero
    dp_ds = (-on_c(Ps.subs(z, z0))*t.diff().invert(t)).rem(t)
    for g, j in [(sy.Integer(1), j0), (s, j1)]:
        val = (on_c(j)*dp_ds*yy.invert(t)).rem(t)
        assert trace(val, t) == 36*inv(root*F_T)*at(g) % prime

    val = (yy*dp_ds*on_c(2*U*V*D).invert(t)*L).rem(t)
    assert trace(val, t) == -6*root*T0*inv(F_T) % prime
    assert at(M) % prime

    discs = tuple(int(poly.discriminant()) % prime for poly in (r, t, on_y(B), on_c(H)))
    assert discs == expected and all(discs)
    print(prime, "discriminants", discs, "coprimalities and six matrix traces OK")


if __name__ == "__main__":
    cubics_and_moments()
    graphs()
    derivatives()
    witness(397, 2, 2, 0, 17, 85, (267, 220, 366, 48))
    witness(283, 4, 3, 2, 73, 4, (118, 168, 260, 48))
