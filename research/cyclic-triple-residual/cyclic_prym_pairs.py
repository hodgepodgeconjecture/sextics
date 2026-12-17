"""Quartic pairs followed by the genus-four Prym. Exact arithmetic.

Python 3.10+, SymPy, NumPy and PyYAML. Prepared with OpenAI Codex assistance.
"""
from collections import Counter

import sympy as sp
from sympy.polys.rings import ring

from small_denominator_bound import monomials, polynomial, source, weight

S, x, y, z, a, R, t = ring("x,y,z,a,R,t", sp.QQ)
k = sp.QQ(5, 7)
w = z*z - 4
D = w - 4*k*k*a
L = k*(t+x*y)
M = 1+t**2+x**6+y**6+k*(R**2*x*y+R*y**3+R*y*t+t*x*y)
G = w*(M-z*R**3)+L**2
b = G.coeff_wrt(t, 1)
c = G.coeff_wrt(t, 0)
Q = (D*c+a*b**2).exquo(w)


def split(e):
    """Strip T^i. Return the M, U, W coefficients, with t = T^3."""
    u, _, j, i, l, h = e
    assert u-h in (0, 3, -3)
    g = R**min(u, h)*x**i*y**l*t**(j//3)
    return tuple(g if u-h == d else S.zero for d in (0, 3, -3))


def coefficients(F):
    assert F.degree(R) <= 3
    return tuple(F.coeff_wrt(R, i) for i in range(4))


def invariants():
    r, s, h, l = coefficients(Q)
    assert l == -z*D
    I, J = h*h-3*l*s, 2*h**3-9*l*h*s+27*l*l*r
    disc = h*h*s*s - 4*l*s**3 - 4*h**3*r - 27*l*l*r*r + 18*l*h*s*r
    assert 27*l*l*disc == 4*I**3-J**2
    H = h*s-9*l*r
    b0, b1, u, v = coefficients(b)
    assert not (u or v)
    return disc.exquo(D), (2*I*b0-H*b1).exquo(D), I, J, H


P, K, I, J, H = invariants()


def jet(e):
    m, u, v = split(e)
    g = w*m+(2*u-z*v)*L
    assert g.degree(t) <= 2
    dD = -4*a*g.coeff_wrt(t, 2)
    db = g.coeff_wrt(t, 1)
    dc = g.coeff_wrt(t, 0)
    assert db.degree(R) <= 1 and dc.degree(R) <= 3
    dQ = (dD*c+D*dc+2*a*b*db).exquo(w)
    r, s, h, l = coefficients(Q)
    dr, ds, dh, dl = coefficients(dQ)
    dI = 2*h*dh-3*(dl*s+l*ds)
    dH = dh*s+h*ds-9*(dl*r+l*dr)
    dDisc = (-2*J*dr+(2*h*h*s-12*l*s*s+18*l*h*r)*ds
             +(2*h*s*s-12*h*h*r+18*l*s*r)*dh
             +(-4*s**3-54*l*r*r+18*h*s*r)*dl)
    dP = (dDisc-P*dD).exquo(D)
    b0, b1 = coefficients(b)[:2]
    c0, c1 = coefficients(db)[:2]
    dK = (2*dI*b0+2*I*c0-dH*b1-H*c1-K*dD).exquo(D)
    return dQ, dP, dK


def quartic():
    U, V, j, B, E, N = sp.symbols("U V j B E N")
    Z, S1 = j+1/j, j-1/j
    q = U**2+(j*B-E)/S1*U+j*V
    p = U**2+(E-B/j)/S1*U+V/j
    g = N-Z*V+(B*B-Z*B*E+E*E)/S1**2
    assert sp.cancel(q*p+U**2*g-U**4-B*U**3-N*U**2-E*V*U-V**2) == 0
    assert sp.cancel(j*sp.diff(Z, j)-S1) == 0
    r0, r1 = sp.symbols("r0 r1", nonzero=True)
    # The normalized trace on the pair uses roots on q and the derivative q_U.
    q1 = j*sp.diff(q, j)
    total = (q1.subs(U, r0)/r0-q1.subs(U, r1)/r1)/(r0-r1)
    assert sp.cancel(total.subs(V, r0*r1/j)+1) == 0


def normalize():
    """Compare the transferred coefficients to sixth powers before taking roots."""
    g, d, f, v, B1, C3, lam, disc = sp.symbols(
        "g d f v B1 C3 lam disc", nonzero=True)
    # N = g, T = f theta, A = g/f^6. M2 = v, C1 = g/d.
    A = g/f**6
    ell = B1*d*f**3/g
    p, n = v*d**2/g, C3*d**3/g
    delta = d**6*disc/g**4
    y6 = ell**6*(A*lam)**2*(A*lam+sp.Rational(1, 4))*delta**5
    Y6 = ell**18*(A*lam)**4*(A*lam+sp.Rational(1, 4))**5*delta
    dp = ell**2*A
    pos = (d*f/g*dp*(9*n-p))**6/y6
    neg = (d*f**2/g*ell*dp)**6/Y6
    polar = B1*(9*g*C3-v*g/d)
    assert sp.cancel(pos*lam**2*(1+4*A*lam)*disc**5-4*polar**6) == 0
    assert sp.cancel(neg*lam**4*(1+4*A*lam)**5*disc-4**5) == 0
    r, q0, q1, q2, q3 = sp.symbols("r q0 q1 q2 q3")
    b2, b1 = q2**2-3*q3*q1, q2*q1-9*q3*q0
    hh = q0+q1*r+q2*r**2+q3*r**3
    assert sp.expand(9*hh*q3-hh.diff(r)*(q2+3*q3*r)+2*b2*r+b1) == 0
    # The motion lam = a w/D, J = d(lam)/da.
    aa, ww, A, P0 = sp.symbols("a w A P")
    dd = ww*(1-4*(A-1)*aa)
    val = aa*ww/dd
    jac = sp.cancel(sp.diff(val, aa))
    assert sp.cancel(jac-ww**2/dd**2) == 0
    for i, j, l, power in ((2, 1, 5, (ww*dd)**6), (4, 5, 1, 1)):
        ratio = (aa**i*(1+4*aa)**j*P0**l
                 / (val**i*(1+4*A*val)**j*(P0/dd**3)**l))
        assert sp.cancel(jac**6*ratio/ww**3-power) == 0


def open_set():
    xx, yy, zz = map(sp.Integer, (1, 2, 3))
    r, aa = sp.symbols("R a")
    cv = {sp.Symbol("x"): xx, sp.Symbol("y"): yy, sp.Symbol("z"): zz}
    bv = b.as_expr().subs(cv)
    C = c.as_expr().subs(cv)/(zz**2-4)
    coeff = bv.diff(r)
    r0 = -bv.subs(r, 0)/coeff
    g, h = C.subs(r, r0), C.diff(r).subs(r, r0)
    assert g*h*coeff != 0
    d = g/h
    n = sp.Poly(C, r).nth(3)*d**3/g
    assert n*(1-27*n) != 0
    p = sp.Poly(P.as_expr().subs(cv), aa)
    assert p.degree() == 3 and p.discriminant() != 0
    assert p.eval(0)*p.eval(-sp.Rational(1, 4))*p.eval((zz**2-4)/(4*sp.Rational(5, 7)**2)) != 0
    # Independence of the normalized curve moduli, using ell^2, m and n.
    X, Y, Z = sp.symbols("x y z")
    r0 = -b.as_expr().subs(r, 0)/b.as_expr().diff(r)
    A = 1+sp.Rational(25, 49)/(Z**2-4)
    C = c.as_expr()/(Z**2-4)
    g, h = C.subs(r, r0), C.diff(r).subs(r, r0)
    d = g/h
    ell2 = (sp.Rational(5, 7)*Y*d)**2/(A*g)
    m = C.diff(r, 2).subs(r, r0)*d**2/(2*g)
    n = -Z*d**3/g
    det = sp.Matrix([ell2, m, n]).jacobian((X, Y, Z)).subs(cv).det()
    assert det != 0
    print("Normalized moduli Jacobian nonzero at (1,2,3), open conditions OK")


def scaling():
    u = 3*k*x-12*(R+x)
    m = k*(2*R**2*x+R*y**2-(2*R+3*x)*t)-6*y*(R+x)**2
    # Check the nine monomials upstairs including their actual exponents.
    U, V, T, X, Y, W = coords = sp.symbols("u v T x y w")
    F = sum(sp.Rational(q, 7)*sp.prod(b**i for b, i in zip(coords, e))
            for e, q in polynomial.items())
    h = U**3+Y*(U*W+V*X)
    N = sp.Poly(sp.cancel(T*(U*F.diff(U)-T*F.diff(T)+6*(T**6-h**2))/Y), *coords)
    assert len(N.terms()) == 9
    dQ, dP = S.zero, S.zero
    tot = [S.zero]*3
    for e, v in N.terms():
        assert weight(e) == (1, 0, 1) and max(e) <= 4 and sum(e) == 6
        r = sp.QQ.convert(v)
        tot = [s+r*p for s, p in zip(tot, split(e))]
        q, p, _ = jet(e)
        dQ += r*q
        dP += r*p
    assert tot == [m, u, 0]

    def velocity(g):
        return -3*z*g.diff(z)-6*(a+sp.QQ(49, 25))*g.diff(a)

    assert velocity(D) == -6*D
    assert y*dQ == velocity(Q)+R*Q.diff(R)+6*Q
    assert y*dP == velocity(P)+24*P
    h = a**4*(1+4*a)**5
    assert 25*(5*h-(a+sp.QQ(49, 25))*h.diff(a))*a*(1+4*a) == -(400*a*a+1739*a+196)*h
    assert P.coeff_wrt(y, 0) == -27*z**2*D**3*(1+x**6)**2
    assert not P.coeff_wrt(y, 1)
    print("Nine-term scaling and boundary at y = 0 OK")


def labels():
    assert source == (3, 0, 0, 3, 0, 0)
    # Recover the quartic from the record before differentiating.
    power = {q: S.zero for q in (-6, -3, 0, 3, 6)}
    for e, coeff in polynomial.items():
        assert e[2] % 3 == 0
        u, _, j, i, l, h = e
        power[u-h] += sp.QQ(coeff, 7)*R**min(u, h)*x**i*y**l*t**(j//3)
    assert power == {-6: 1, -3: 0, 0: M, 3: L, 6: 1}
    assert Q == (D*(1+x**6+y**6-z*R**3+k*R**2*x*y+k*R*y**3)
                 +k**2*y**2*(x**2+a*(w*(R+x)**2+4*k*x*(R+x))))
    for p, dims, count in ((P, (12, 12, 8, 3), 399), (K, (6, 7, 5, 1), 41)):
        assert p.degrees() == dims+(0, 0) and len(p) == count
        assert all((u+v+j) % 2 == 0 for u, v, j, *_ in p)
    factors = Counter()
    for e in monomials(6):
        if max(e) > 4 or weight(e) not in ((1, 0, 1), (0, 0, 1)):
            continue
        i = e[2] % 3
        dQ, dP, dK = jet(e)
        assert dP and all((u+v+j) % 2 == 1 for u, v, j, *_ in dP)
        assert all((u+v+j) % 2 == 1 for u, v, j, *_ in dK)
        if e == (0, 4, 1, 1, 0, 0):
            assert dQ == x*D and dP == -2*x*J
        if e == source:
            assert dQ == 2*k*x**3*y*(x+2*a*k*(R+x))
            assert (len(dP), len(dK)) == (136, 12)
            print("Source variation terms", len(dP), len(dK))
        factors[i, e[0]-e[5]] += 1
    assert factors == {(0, 0): 27, (0, 3): 7, (0, -3): 7,
                       (1, 0): 19, (1, 3): 3, (1, -3): 4}
    print("Jet polynomiality and parity on all labels", sorted(factors.items()))


if __name__ == "__main__":
    quartic()
    normalize()
    open_set()
    labels()
    scaling()
