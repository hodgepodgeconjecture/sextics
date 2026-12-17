"""Weighted elliptic traces on the proper wave curves.

Python 3.10+, SymPy, NumPy, PyYAML and python-flint.
Prepared with OpenAI Codex assistance.
"""
import sympy as s
from flint import nmod_mat, nmod_poly

import cyclic_prym_wave_targets as fixed

p0 = 1009
Z, m, b, c, n, u, R = s.symbols("Z m b c n u R")
z = Z**3
o = u**6+c*u**2+n
q = -z*R**3+m*R**2+b*u*R+o
I, J = m*m+3*z*b*u, 2*m**3+9*z*m*b*u+27*z*z*o
D = s.discriminant(q, R)
G0 = 2*I*J.diff(u)-3*I.diff(u)*J


def moments():
    assert (4*I**3-J**2-27*z*z*D).expand() == 0
    assert (G0*J-27*z*z*(3*D*I.diff(u)-I*D.diff(u))).expand() == 0
    v = s.Symbol("v")
    general = s.Poly(J**2-v*I**3, u)
    assert general.degree() == 12 and general.nth(11) == general.nth(10) == 0
    assert s.degree(G0, u) == 6 and s.degree(D, u) == 12
    assert D.expand().coeff(u, 11) == 0 and D.expand().coeff(u, 12) == -27*z*z
    for i in range(4):
        for j in range(7-2*i):
            h = [u**j*int(a == i) for a in range(4)]
            dI = 2*m*h[2]+3*z*h[1]-3*b*u*h[3]
            dJ = ((6*m**2+9*z*b*u)*h[2]+9*z*m*h[1]+27*z*z*h[0]
                  -(9*m*b*u+54*z*o)*h[3])
            numer = (2*I*dJ-3*J*dI).expand()
            for power in (1, 2):
                assert s.degree(numer, u) <= 12-power
                lead = numer.coeff(u, 11-power)
                assert lead == -243*z**3*int(i == 1 and j == 5-power)
    print("Newton sums and two coefficient functionals on all 16 directions OK")


def labels():
    # The only nonzero projected directions use these six monomials.
    allowed = {(0, j) for j in (1, 3, 4)} | {(1, j) for j in (0, 2, 3)}
    used = {}
    for label in fixed.labels:
        f = fixed.jet(label)
        take = {(i, j) for _, _, _, i, j, _ in f if (i, j) in allowed}
        if take:
            used[label] = take
    expected = {(0, 0, 1, i, 2-i, 3): {(0, 1), (1, 0)} for i in range(3)}
    expected[0, 2, 1, 0, 0, 3] = {(0, 3), (1, 2)}
    for i in range(2):
        expected[0, 4, 1, i, 1-i, 0] = {(0, 4)}
    expected[1, 3, 1, 0, 0, 1] = {(1, 3)}
    assert used == expected
    print("Seven labels with nonzero coordinates out of", len(fixed.labels))


def check_fiber():
    # Work with the actual raw variables at x=a=1, Z=2.
    k = s.Rational(5, 7)
    w, d = 8**2-4, 8**2-4-4*k*k
    at = {Z: 2, m: k+k*k*w/d, b: k+2*k*k*(w+2*k)/d,
          c: k*k*(1+w+4*k)/d, n: 2}

    def value(f):
        return nmod_poly([int(v.p)*pow(int(v.q), -1, p0) % p0
                          for v in reversed(s.Poly(f.subs(at), u).all_coeffs())], p0)

    P, v, i, g = map(value, (D, u, I, G0))
    assert P.degree() == 12 and P.gcd(P.derivative()) == 1
    inv = P.derivative().xgcd(P)[1]
    gf = g*2/(81*8**2 % p0)
    assert g.degree() == 6

    def col(f):
        return [int(((v**j*f*inv % P)[11])/P[12]) for j in range(9)]

    def eval_at(f, a):
        return sum(qj*int(a[j]) for j, qj in enumerate(col(f))) % p0

    ep = s.Symbol("ep")

    def variation(h):
        return value(s.discriminant(q.subs(at)+ep*h, R).diff(ep).subs(ep, 0))

    def rank(seq):
        return nmod_mat([col(f) for f in seq], p0).rank()

    first = [variation(h) for h in (R**2, u*R, u**2)]
    elliptic = i*g
    basis = first+[elliptic]
    for f in basis:
        assert eval_at(f, v*gf) == eval_at(f, v*v*gf) == 0
    assert rank(first) == 3 and rank(basis) == 4
    assert rank(basis+[variation(h) for h in (u, u**3, u**4, R*u**3, R*u**4)]) == 9
    # Use the actual deformation velocities, including all scale factors.
    used = []
    for label in fixed.labels:
        raw = fixed.jet(label).as_expr().subs(dict(zip(
            s.symbols("x z a R u"), (1, 8, 1, R, u))))/d
        f = variation(raw)
        assert not eval_at(f, v*gf)
        expected = int(label == (1, 3, 1, 0, 0, 1))
        assert (36*eval_at(f, v*v*gf)-expected) % p0 == 0
        if rank(basis+[f]) == 5:
            used.append(f)
    assert len(used) == 7 and rank(basis+used) == 8
    print("Raw residue ranks 3, 4, 8, 9 and the 26 moment pairs OK")


def osculating():
    x, l, t = s.symbols("x l t")
    k = s.Rational(5, 7)
    w = z*z-4
    a = l*w/(w+4*k*k*l)
    d = w-4*k*k*a
    L = 1+4*(1+k*k/w)*l
    assert s.cancel(d-w*w/(w+4*k*k*l)) == 0
    assert s.cancel(1+4*a-w*L/(w+4*k*k*l)) == 0
    M = k*x+k*k*l
    B = k+2*k*k*x*(1+2*k/w)*l
    C = k*k*x*x*(1/w+(1+2*k/w)**2*l)
    assert s.cancel(C-k*k*x*x*(1+a*(w+4*k))/d) == 0
    d3, d2 = B/Z, C+M**2/(3*Z**4)
    d1, d0 = B*M/(3*z), 1+x**6+2*M**3/(27*z**2)
    g = t**2/Z+M/(3*z)
    shifted = -z*g**3+M*g*g+B*t*g+t**6+C*t*t+1+x**6
    assert s.cancel(shifted-d3*t**3-d2*t*t-d1*t-d0) == 0
    r0, r1, r2, e0, dz = s.symbols("r0 r1 r2 e0 dz")
    r, e = r0+r1*t+r2*t*t, e0+r2*t
    dot_m = -6*Z*dz*t*t-6*Z**2*t*r+9*Z**2*t*t*e
    dot_n = -3*Z**2*dz+3*Z**3*e
    assert (dot_m-2*g*dot_n).expand().coeff(t, 3) == -3*Z**2*r2

    F = l*L*(d2*d2*d1*d1-4*d3*d1**3-4*d2**3*d0-27*d3*d3*d0*d0
             + 18*d3*d2*d1*d0)

    def val(f):
        co = s.Poly(f.subs({x: 2, Z: 3}), l).all_coeffs()
        return nmod_poly([int(v.p)*pow(int(v.q), -1, p0) % p0 for v in co[::-1]], p0)

    f, fx, fz, b0 = map(val, (F, F.diff(x), F.diff(Z), l))
    assert f.degree() == 11 and f.gcd(f.derivative()) == 1
    rows = [fx, b0*fx, fz, b0*fz]+[b0**i*f.derivative() for i in range(4)]
    minor = nmod_mat([[int((row % f)[i]) for i in range(8)] for row in rows], p0).det()
    assert minor == 205
    print("Osculating coefficient and tangency minor", minor)


if __name__ == "__main__":
    moments()
    labels()
    check_fiber()
    osculating()
