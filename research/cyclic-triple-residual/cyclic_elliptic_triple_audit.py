"""Polynomial identities and direct evaluation for cyclic-elliptic-triple.md."""
import sympy as sp

from cyclic_elliptic_triple import constants, exact, pack
from small_denominator_bound import polynomial


def identities():
    e, j, k, u, q, v, A, B, C = sp.symbols("e j k u q v A B C")
    T, X, W = u+e*A, j*(v+e*C), j*(q+e*B)
    mixed = 0
    for powers, coeff in polynomial.items():
        if coeff == 7:
            assert max(powers) == 6
            continue
        assert coeff == 5
        i, l, n, r, s, t = powers
        assert n % 3 == 0
        mixed += u**i*v**l*k**(n//3)*T**n*X**r*q**s*W**t
    # k denotes K^3. Remove the exact multiple (7+7K^6+5K^3)u^6.
    mixed -= k*u**6
    assert len(polynomial) == 12
    at_five = {k: 3, j: 2}
    expected = 3*u**3*q*v**2+3*u**2*q**3*v+2*u*q**4*v+u**4*q**2
    assert sp.Poly(mixed.subs(at_five).subs(e, 0)-expected,
                   u, q, v, modulus=5).is_zero
    sub = {u: e**3*u, q: e**2*q, A: e**2*A, B: e*B, C: e**11*C}
    scaled = sp.expand(mixed.subs(sub, simultaneous=True))
    assert sp.rem(scaled, e**11, e) == 0
    initial = scaled.coeff(e, 11).subs(at_five)
    initial -= 7*((q+B)**6-q**6+6*v**5*C)
    target = (2*v**2*q*(u**3+3*(u+A)**3)+2*v*u*q**3*(q+B)
              - 2*(q**5*B+B**5*(q+B)+v**5*C))
    assert sp.Poly(initial-target, v, u, q, A, B, C, modulus=5).is_zero

    Z, f, D, a, b, L, M, g, c, w = sp.symbols("Z f D a b L M g c w")
    loc = target.subs({u: Z**3+f*Z**2+g*Z+c, q: Z**2+D, C: 0,
                       A: L*Z**2+a*Z+b, B: M*Z+w})
    P = sp.Poly(loc, Z, v, f, D, a, b, L, M, g, c, w, modulus=5).as_expr()
    for i, var, slope in [(10, w, -2), (9, g, 2*v-v**2), (8, c, 2*v-v**2)]:
        assert sp.diff(P.coeff(Z, i), var) == slope
    assert not P.coeff(Z, 10).has(g, c, b, D)
    assert not P.coeff(Z, 9).has(c, b)
    assert all(sp.Poly(P.coeff(Z, i), D, b, g, c).total_degree() <= 1
               for i in [9, 8])
    # g is affine in D and c is affine in D,b after the preceding solves.
    for i in (7, 6):
        terms = sp.Poly(P.coeff(Z, i), D, g, b, c).monoms()
        assert all(sum(t) <= 2 for t in terms)
        assert all(t[2]+t[3] <= 1 for t in terms)
        if i == 7:
            assert all(sum(t) <= 1 or t[2]+t[3] == 0 for t in terms)
    print("Leading polynomial, three linear solves and cubic elimination degrees verified.")


def evaluate(p):
    # No reduction of a polynomial in the pencil coordinate here. At each
    # sample keep Y formal and multiply modulo Y^2=H(x) from the outset.
    m = 5**8
    rows, quartic = pack(p, m)
    j, K = constants(m)
    assert (j*j+1) % m == (7*K**6+5*K**3+7) % m == 0
    zero, one = (0, 0), (1, 0)

    def plus(a, b):
        return (a[0]+b[0]) % m, (a[1]+b[1]) % m

    def mul(a, b):
        return ((a[0]*b[0]+2*a[1]*b[1]) % m, (a[1]*b[0]+a[0]*b[1]) % m)

    def at(coefs):
        ans = zero
        for a in reversed(coefs):
            ans = plus(mul(ans, x), tuple(map(int, a)))
        return ans

    def add(a, b):
        return plus(a[0], b[0]), plus(a[1], b[1])

    def times(a, b):
        A, B = a
        D, E = b
        return plus(mul(A, D), mul(H, mul(B, E))), plus(mul(A, E), mul(B, D))

    def scale(n, y):
        return times(((int(n), 0), zero), y)

    for i in range(19):
        x = (i % 5, i//5)
        H = at(quartic.T)
        u, q, v, A, B, C = [(at(t[:4]), at(t[4:])) for t in rows.transpose(1, 2, 0)]
        coords = [u, v, scale(K, add(u, scale(5, A))), scale(j, add(v, scale(5, C))),
                  q, scale(j, add(q, scale(5, B)))]
        total = zero, zero
        for powers, k in polynomial.items():
            term = (int(k), 0), zero
            for a, n in zip(coords, powers):
                for _ in range(n):
                    term = times(term, a)
            total = add(total, term)
        assert total == (zero, zero)
    print("All 19 evaluations vanish in the two-dimensional algebra modulo 5^8.")


if __name__ == "__main__":
    identities()
    for beta in (5, 23):
        evaluate(exact(beta))
