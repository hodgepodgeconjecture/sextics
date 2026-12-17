"""Coefficient shifts, full cubic operators and a moving pole test.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache
from math import comb, factorial, prod

import flint
import sympy as s
from sympy.polys.rings import ring

import cyclic_prym_wave as wave


prime = 1009
A, B, C = xyz = s.symbols("A B C")
point = {A: 1, B: 2, C: 3}


def triangle(n):
    return [(m, i, j) for m in range(n+1)
            for i in range(3*m+1) for j in range(6*m-2*i+1)]


@lru_cache(None)
def e(m, i, j):
    assert m >= 0 and i >= 0 and j >= 0 and 2*i+j <= 6*m
    return s.Symbol(f"T{m}_{i}_{j}")


def shifts(n):
    """The rows (R), (V), (E), (Q), (P)."""
    for m, i, j in triangle(n):
        w = 2*i+j
        if m == 0:
            continue
        if w+4 <= 6*m:
            r = -3*e(m, i+2, j)+2*A*e(m, i+1, j)+B*e(m, i, j+1)
            yield r+(i*e(m-1, i-1, j) if i else 0)
        if w+5 <= 6*m:
            r = 6*e(m, i, j+5)+B*e(m, i+1, j)+2*C*e(m, i, j+1)
            yield r+(j*e(m-1, i, j-1) if j else 0)
        if w+6 <= 6*m:
            f = e(m-1, i, j)
            yield ((w+5-6*m)*f-6*e(m, i, j)-2*A*e(m, i+2, j)
                   -3*B*e(m, i+1, j+1)-4*C*e(m, i, j+2))
            yield ((1-3*m)*f+3*(e(m, i+3, j)-e(m, i, j+6)-e(m, i, j)
                   -A*e(m, i+2, j)-B*e(m, i+1, j+1)-C*e(m, i, j+2)))
    yield 2*A*e(1, 2, 1)+3*B*e(1, 1, 2)+4*C*e(1, 0, 3)+6*e(1, 0, 1)


def word(m, j):
    """A product of m derivatives with r exponent j."""
    return e(m, j, 2*m-j)


def words(n):
    return [word(m, j) for m in range(n+1) for j in range(2*m+1)]


def diff(g, i):
    return g.diff(xyz[i])+sum(g.diff(word(m, j))*word(m+1, j+2-i)
                              for m in range(3) for j in range(2*m+1))


def operators():
    def a(g):
        return diff(g, 0)

    def b(g):
        return diff(g, 1)

    def c(g):
        return diff(g, 2)

    def d0(g):
        return -(g+2*A*a(g)+3*B*b(g)+4*C*c(g))/6

    h = word(0, 0)
    k = d0(h)
    k2 = d0(k)-k
    u = (2*A*a(k)+B*b(k)+k)/3
    v = (2*A*b(k)+B*c(k))/3
    p = (3*a(a(h))-2*A*u-B*v)/2
    t = (3*a(h)-2*A*p)/B
    w = (3*b(a(h))-2*A*v-t)/B
    z = (3*a(c(h))-2*A*w)/B
    p0 = -(5*p+2*A*u+3*B*v+4*C*w)/6
    t0 = -(6*t+2*A*v+3*B*w+4*C*z)/6
    f05 = -(B*p0+2*C*t0)/6
    f32 = (2*A*a(c(h))+B*b(c(h))+c(h))/3
    f23 = (2*A*b(c(h))+B*c(c(h)))/3
    r = -6*t-2*A*(2*A*b(h)+B*c(h))/3
    r1 = -6*w-2*A*f32-3*B*f23
    r2 = -6*z-2*A*f23-4*C*f05
    f14 = (B*r1+C*r2-r)/(7*B*C)
    g = (r2-3*B*f14)/4
    return [a(p)-u, b(p)-v, c(p)-w, 6*b(c(c(h)))+B*a(k2)+2*C*b(k2),
            6*c(c(c(h)))+B*b(k2)+2*C*c(k2)+k2, b(g)-f14, c(g)-f05]


def mod(c):
    q = s.Rational(c)
    return int(q.p)*pow(int(q.q), -1, prime) % prime


def mat(rows, cols):
    eqs = [r.subs(point).expand() for r in rows]
    m, z = s.linear_eq_to_matrix(eqs, cols)
    assert z.is_zero_matrix
    return flint.nmod_mat([[mod(c) for c in row] for row in m.tolist()], prime)


def columns(polys, n):
    return flint.nmod_mat([[int(f.get((i,), 0)) for f in polys]
                           for i in range(12*n+1)], prime)


def exact(p, n):
    v, = p.ring.gens
    return [6*(v**j).diff(v)*p-(6*n-5)*v**j*p.diff(v) for j in range(12*n-9)]


def check_table(n):
    ts = triangle(n)
    cols = [e(*t) for t in ts]
    rows = list(shifts(n))
    basis = words(2) if n >= 2 else [e(1, i, j) for i in range(2) for j in range(5)
                                      if (i, j) != (0, 1)]
    # In the last basis use (P) to eliminate the first moment in v.
    m = mat(rows, cols)
    assert m.rank() == len(ts)-9
    assert mat(rows+basis, cols).rank() == len(ts)
    print("Order, rows, columns, rank", n, len(rows), len(ts), m.rank())

    # Evaluate every moment independently by ordinary coefficient derivatives.
    _, q0, q1, q2, q3 = ring("q0 q1 q2 q3", s.ZZ)
    dis = (q2**2*q1**2-4*q3*q1**3-4*q2**3*q0
           -27*q3**2*q0**2+18*q3*q2*q1*q0)
    f = wave.at(wave.p)
    v, = f.ring.gens

    @lru_cache(None)
    def jet(m0, i):
        if m0 == 0:
            return dis.ring.one
        r = min(3, i)
        pol = jet(m0-1, i-r)
        return 6*pol.diff(r)*dis-(6*m0-5)*pol*dis.diff(r)

    def ev(g):
        t = (v**6+3*v**2+1, 2*v, 1, -1)
        return sum(int(c)*t[0]**i*t[1]**j*(-1)**l
                   for (i, j, k, l), c in g.items())

    assert ev(dis) == f
    raw = [v**j*ev(jet(m0, i))*(6*f)**(n-m0) for m0, i, j in ts]
    assert all(g.degree() <= 12*n for g in raw)
    values = columns(raw, n)
    proj = columns(exact(f, n), n).transpose().nullspace()
    left = proj[0].transpose()
    assert proj[1] == 10
    reduced = left*values
    assert reduced.rank() == 9 and (reduced*m.transpose()).rank() == 0
    if n == 3:
        block = mat(operators(), words(3))
        tail = flint.nmod_mat([r[-7:] for r in block.tolist()], prime)
        assert int(tail.det()) == 509
        ind = [cols.index(w) for w in words(3)]
        sm = flint.nmod_mat([[row[i] for i in ind] for row in reduced.tolist()], prime)
        assert (sm*block.transpose()).rank() == 0
        print("Top determinant modulo 1009", tail.det())


def check_pole():
    v, t, a, b, c, u = s.symbols("v t a b c u")
    i = wave.I.as_expr()
    j = wave.J.as_expr()
    p = wave.p.as_expr()
    h = wave.H.as_expr()

    def dot(g):
        return sum(g.diff(x)*y for x, y in zip([A, B, C, v], [a, b, c, u]))

    def at(g):
        return g.subs(v, t)

    # Multiply lambda and rho by 27p(t).
    d = 27*at(p)
    lam = 27*at(dot(p))
    rho = at(3*j*dot(i)-2*i*dot(j))
    r = s.div(lam*i-3*d*dot(i)-rho*j, v-t, v)
    f = s.div(-lam*j+2*d*dot(j)+4*rho*i**2, v-t, v)
    assert s.expand(r[1]) == s.expand(f[1]) == 0
    r = s.expand(r[0]+rho*j.diff(v)/6)
    f = s.expand(f[0]-rho*i*i.diff(v))
    assert s.degree(r, v) <= 4 and s.degree(f, v) <= 5
    assert s.expand((v-t)*(4*i**2*r+j*f-rho*h/3)-27*(lam*p-d*dot(p))) == 0
    print("Moving projection and both degree bounds OK")


def check_slice():
    # Powers of the C derivative by a univariate Taylor recurrence.
    _, v = ring("v", s.GF(prime))
    u = v**6+3*v**2+1
    p = (2*v)**2+4*(2*v)**3-4*u-27*u**2-36*v*u
    p1 = (-4-54*u-36*v)*v**2
    p2 = -27*v**4
    i, j = 1+6*v, 2+18*v+27*u
    h = i*(2*i*j.diff(v)-3*i.diff(v)*j)
    jets = [p.ring.one]
    for k in range(1, 9):
        t = -(6*k-5)*p1*jets[-1]
        if k >= 2:
            t -= (6*k-10)*6*(k-1)*p*p2*jets[-2]
        # Independent binomial expansion of (1+(p1*s+p2*s^2)/p)^(-1/6).
        direct = sum(p**b*p1**(k-2*b)*p2**b*6**b*(factorial(k)//factorial(k-b))
                     *comb(k-b, b)*prod(-1-6*l for l in range(k-b))
                     for b in range(1+k//2))
        assert direct == t
        jets.append(t)
    pols = (exact(p, 8)+[g*p**(8-k) for k, g in enumerate(jets)]+[h*p**7])
    m = columns(pols, 8)
    assert int(m.det()) == 884
    f = wave.p.as_expr().subs({A: 1, B: 2})
    v = s.Symbol("v")
    pt = s.Poly(f.subs(v, C), C, modulus=prime)
    disc = s.Poly(s.discriminant(f, v), C, modulus=prime)
    assert pt.degree() == 12 and pt.is_sqf and pt.gcd(disc).degree() == 0
    print("Slice determinant, degree, gcd degree", m.det(), pt.degree(), pt.gcd(disc).degree())


def rational_check():
    """Direct derivatives before specializing, then pole reduction over Q."""
    v = s.Symbol("v")
    f = s.Poly(wave.p.as_expr().subs({A: 1, B: 2}), C, v, domain=s.ZZ)
    p = s.Poly(f.eval(C, 3), v, domain=s.QQ)
    h = s.Poly(wave.H.as_expr().subs(point), v, domain=s.QQ)
    pr = p.diff()
    inv = s.invert(pr, p)

    def compact(g, m):
        for j in range(m, 0, -1):
            t = -(6*g*inv % p).quo_ground(6*j-5)
            g = (g-t.diff()*p+t*pr*s.Rational(6*j-5, 6)).exquo(p)
        assert g.degree() <= 10
        return [g.nth(j) for j in range(11)]

    rows = []
    num = s.Poly(1, C, v, domain=s.ZZ)
    for k in range(9):
        rows.append(compact(s.Poly(num.eval(C, 3), v, domain=s.QQ), k))
        num = 6*num.diff(C)*f-(6*k+1)*num*f.diff(C)
    rows.append(compact(h, 1))
    minor = s.Matrix(rows)[:, :10].det(method="domain-ge")
    assert minor and mod(minor) == 830
    print("Rational pole reduction, ten columns independent, minor modulo 1009", mod(minor))


if __name__ == "__main__":
    for level in (1, 2, 3):
        check_table(level)
    check_pole()
    check_slice()
    rational_check()
