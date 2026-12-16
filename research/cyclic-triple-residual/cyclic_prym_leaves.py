"""Prym moduli, the constant-moduli direction and three residue tests.

Run with assertions enabled. Prepared with OpenAI Codex assistance.
"""

from functools import lru_cache

import numpy as np
import sympy as sp

from cyclic_five_direction_growth import rank
from small_denominator_bound import monomials, polynomial, weight


def identities():
    l, m, n, p = sp.symbols("ell m n p")
    D = lambda x: x**2-4*x**3-4*n+18*n*x-27*n**2
    b = m-l**2/4
    A, B, C = 4, 36*n-1, -15*n
    P = lambda x: A*x**2+B*x+C
    R = 2*n*(27*n-1)
    U = l*(A*(m+b)+B)/2
    W = lambda f: U*f.diff(l)+P(m)*f.diff(m)+R*f.diff(n)
    log = lambda f: sp.cancel((W(f)+P(p)*f.diff(p))/f)
    zero = lambda f: sp.cancel(f) == 0
    assert zero(W(b)-P(b))
    assert zero(log(D(p))-12*p-108*n+2)
    div = U.diff(l)+P(m).diff(m)+R.diff(n)
    assert zero(div-W(l**3*R)/(l**3*R))
    alpha = l**2/3-2*m-18*n+sp.Rational(1, 3)
    assert zero(18*alpha+2*log(D(b))+log(D(m)))
    minus = U/l+P(p).diff(p)-(5*log(p-b)+4*log(p-m)+log(D(p)))/6
    plus = P(p).diff(p)-(log(p-b)+2*log(p-m)+5*log(D(p)))/6
    delta = B/2-(A*(b+2*m)+5*(108*n-2))/6
    assert zero(minus-alpha)
    assert zero(plus+A*p-delta)
    assert zero(p*plus+P(p)-C-(delta+B)*p)
    test = {m: 0, n: 0}
    assert zero(U.subs(test)+l*(1+l**2)/2)
    z = sp.Symbol("z")
    for H, a, j, expected in [
        (alpha, 19, 2, [18, 69, 91]),
        (delta, 14, 1, [3, 8]),
        (delta+B, 20, 2, [18, 75, 112]),
    ]:
        beta = (H+div).subs(test)
        assert zero(beta/U.subs(test)-a/(3*l)+2*j*l/(1+l**2))
        factor = (1+z)**(sp.Rational(a, 3)-1)*(1+z/2)**(-j-1)
        T = sp.series(factor, z, 0, j+1).removeO().expand()
        assert [T.coeff(z, i)*expected[0] for i in range(j+1)] == expected
    z = sp.Symbol("z")
    assert sp.discriminant(D(p), p).expand() == (-16*n*(27*n-1)**3).expand()
    assert zero(D(-2*z-3*z**2).subs(n, z**2+2*z**3))
    k0 = sp.Rational(5, 7)
    critical = {l: k0, m: 0, n: 2}
    assert D(m).subs(critical) and D(b).subs(critical)
    assert (U-P(m)-k0*R/6).subs(critical) == sp.Rational(30805, 1029)
    print("Both transports, integrating factors and residues checked")


def charts():
    x, s, u, v, q, r0 = sp.symbols("x s u v q r0")
    P = lambda t: r0+q/(t-s)
    D = -4*(P(x)-P(0))*(P(x)-P(1))*(P(x)-r0)
    g = lambda t: t*(t-1)*(t-u)**5*(t-v)**4
    assert sp.cancel((P(x)-P(u))**5*(P(x)-P(v))**4*D
                     + 4*q**12*g(x)/((x-s)**12*g(s))) == 0
    a, X, Y, t, h, z = sp.symbols("a X Y t h z")
    k0 = sp.Rational(5, 7)
    P = 1-a*t+(X-Y*t)*h
    A = 1-a**3
    G = (1+a**3)*P**2-k0*h*(X-a**3*Y*t)*P+k0*A*(X-a**2*Y*t+(1-a*t**3)*h)
    r1, d1 = z, z*h
    def ell(r, c, d):
        return k0*(r**3+r*d+c*d)
    def m(r, c, d):
        return r**6+k0*((r**3+r**2)*c*d+r*d**3)
    def diff(F):
        return F(r1, X*d1, d1)-F(a*r1, Y*d1, t*d1)
    assert sp.expand(diff(ell)-k0*z**2*(z*A+h*P)) == 0
    assert sp.cancel((diff(m)/z**6).subs(z, -h*P/A)-A*G/P**2) == 0
    f = sp.Poly(sp.discriminant(G, h), a)
    assert f.degree() == 8
    point = {X: 2, Y: 1, t: -2}
    assert (X**6+1-Y**6-t**6).subs(point) == 0
    f0 = sp.Poly(f.as_expr().subs(point), a)
    assert f0.degree() == 8 and f0.is_sqf
    r, c, d = sp.symbols("r c d")
    coords = (r, c, d)
    mat = sp.Matrix([ell(r, c, d), m(r, c, d), c**6+d**6]).jacobian(coords)
    J = mat.det()
    point = {r: 0, c: 1, d: 1}
    assert mat.subs(point) == sp.Matrix([[k0, k0, k0], [k0, 0, 0], [0, 6, 6]])
    assert (J.diff(c)-J.diff(d)).subs(point) == 72*k0**2
    print("Second point of the same curve and genus-three pair chart checked")


def operators():
    b, m, n, p = sp.symbols("b m n p")
    D = lambda x: x**2-4*x**3-4*n+18*n*x-27*n**2
    P = lambda x: 4*x**2+(36*n-1)*x-15*n
    R = 2*n*(27*n-1)
    a, c = sp.Rational(5, 6), sp.Rational(2, 3)
    rb, rm = a/(p-b), c/(p-m)
    rp = -rb-rm-D(p).diff(p)/(6*D(p))
    assert sp.cancel((m-b)*rb*rm-a*rm+c*rb) == 0
    for i, j, u, v in [(b, m, a, c), (m, b, c, a)]:
        B = (u+sp.Rational(1, 6))*D(i).diff(i)-v*D(i)/(j-i)
        C = u*D(j)/(j-i)
        E = u*(a*D(i).diff(i, 2)/2-4*v*(j-i))
        result = D(i)*u*(u+1)/(p-i)**2+B*u/(p-i)+C*v/(p-j)+E
        h = -u*D(p)/(p-i)
        assert sp.cancel(result-h.diff(p)-h*rp) == 0
    W = lambda f: P(b)*f.diff(b)+P(m)*f.diff(m)+R*f.diff(n)
    c0 = (5-20*b-16*m-216*n)/6
    T = lambda f: W(f)+(28*b+32*m+864*n-19)*f/6
    assert sp.cancel(P(b)*rb+P(m)*rm-R*D(p).diff(n)/(6*D(p))
                     +P(p).diff(p)+P(p)*rp-c0) == 0
    assert sp.cancel(P(b).diff(b)+P(m).diff(m)+R.diff(n)+c0-T(sp.S.One)) == 0
    mixed = lambda f: (m-b)*f.diff(b, m)-f.diff(m)/6+f.diff(b)/3
    op = lambda f: mixed((m-b)*f)
    f = sp.Function("f")(b, m, n)
    assert sp.expand(T(op(f))-op(T(f))) == 0
    l = sp.Symbol("ell")
    f = sp.Function("f")(l, m, n)
    db = lambda h: -2*h.diff(l)/l
    dm = lambda h: h.diff(m)-db(h)
    assert sp.cancel(l**2*db(dm(f))/4-dm(f)/6+db(f)/3+f.diff(l, 2)
                     +l*f.diff(l, m)/2+f.diff(m)/6) == 0
    print("All four operators and the mixed commutator checked")


r, c, d = X = sp.symbols("r c d")
prime = 1009
k = 5*pow(7, -1, prime) % prime
L = k*(r**3+r*d+c*d)
M = r**6+k*((r**3+r**2)*c*d+r*d**3)
N = c**6+d**6
mat = sp.Matrix([L, M, N]).jacobian(X)
adj, J = mat.adjugate(), mat.det()


def labels():
    s, w, T = sp.symbols("s w T")
    axes = r*w**2, 1, T, c*w**3, d*w**3, w
    F = sum(q*sp.prod(x**j for x, j in zip(axes, v))
            for v, q in polynomial.items())
    target = T**6+L*s*T**3+1+s+M*s**2+N*s**3
    assert sp.Poly(F-7*target.subs(s, w**6), *X, T, w, modulus=prime).is_zero
    rows = [[], [], []]
    for v in monomials(6):
        j0, j1, j2 = weight(v)
        if max(v) > 4 or j0 > 1 or (j1, j2) != (0, 1):
            continue
        i, _, t, a, b, z = v
        e, rem = divmod(3+2*i+3*a+3*b+z, 6)
        h = r**i*c**a*d**b
        assert rem == 0
        if (e, t) == (2, 3):
            rows[1].append((h, "exceptional"))
        else:
            j = {(1, 0): -1, (2, 0): 1, (3, 0): 2, (1, 3): 0}[e, t-j0]
            rows[0 if j0 else 2].append((h, j))
    assert list(map(len, rows)) == [26, 4, 37]
    return rows


def residues(z, rows):
    """All twenty points for one z. Keep the second jets modulo f cubed."""
    x = sp.Symbol("x")
    def poly(e):
        return sp.Poly(e, x, modulus=prime)
    H, K = poly(-x**2-k*z), poly(k*(z*x+1))
    A = poly(x**2*(x**2+k*z)**3*((1-k)*z*x**2-k*(z+1)*x+k*(z**2-1)))
    B = poly(k**3*(z*x+1)**4)
    f = A**2+B**2
    assert f.degree() == 20 and f.is_sqf and K.gcd(f).degree() == 0
    # A simple root of L with nonzero J is used for regularity.
    q = poly((1-k)*z*x**2-k*(z+1)*x+k*(z**2-1))
    assert q.degree() == 2 and q.is_sqf and q.gcd(K*H*poly(x)).degree() == 0
    mod = f**3

    def prod(*args):
        value = args[0]
        for a in args[1:]:
            value = (value*a).rem(mod)
        return value

    h = prod(H, K.invert(mod))
    r0 = prod(poly(x), h)
    d0 = prod(r0, h)
    vals = [r0, d0*z, d0]

    @lru_cache(None)
    def word(i, j, l):
        return prod(vals[0]**i, vals[1]**j, vals[2]**l)

    @lru_cache(None)
    def ev(e):
        terms = sp.Poly(e, *X, modulus=prime).terms()
        return sum((word(*v)*int(t) for v, t in terms), poly(0))

    ell = ev(L)
    assert prod(ell, B) == A and ev(M).is_zero and ev(N).is_zero
    ji, di = ev(J).invert(mod), ell.diff().invert(mod)
    # J on this line is nonzero at the simple roots of L from q.
    # Here d, r, c are nonzero, and M=0 solves linearly for d/r.
    assert (A.diff()*B-A*B.diff()).gcd(q).degree() == 0
    b = [[prod(ji, ji, ev(adj[i, j])) for i in range(3)] for j in range(3)]
    e = [-prod(ji, sum(prod(b[j][i], ev(J.diff(X[i]))) for i in range(3)))
         for j in range(3)]

    def derivative(h, j):
        # D_j(h/J) by cofactors, with j in ell,m,n order.
        return prod(ev(h), e[j])+sum(prod(b[j][i], ev(h.diff(X[i])))
                                      for i in range(3))

    tables = []
    for block, group in enumerate(rows):
        columns = []
        for h, j in group:
            if j == "exceptional":
                S = derivative(h, 0)
            elif j == -1:
                S = -5*prod(ev(h), ji)-prod(ell, derivative(h, 0))
            else:
                S = derivative(h, j)
            S1 = prod(S.diff(), di)
            S2 = prod(S1.diff(), di)
            if block == 0:
                value = 9*prod(ell, ell, S2)+69*prod(ell, S1)+91*S
            elif block == 1:
                value = 3*prod(ell, S1)+8*S
            else:
                value = 9*prod(ell, ell, S2)+75*prod(ell, S1)+112*S
            reduced = value.rem(f)
            columns.append([int(reduced.nth(j)) for j in range(20)])
        tables.append(np.array(columns, dtype=np.int64).T)
    return tables


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    identities()
    charts()
    operators()
    rows = labels()
    tables = [np.empty((0, len(g)), dtype=np.int64) for g in rows]
    for z in (160, 309, 469, 540):
        assert pow(z, 6, prime) == prime-1
        tables = [np.vstack([a, b]) for a, b in zip(tables, residues(z, rows))]
        ranks = [rank(m, prime) for m in tables]
        print("Through", z, "ranks modulo", prime, ranks, flush=True)
    assert ranks == [26, 4, 37]
