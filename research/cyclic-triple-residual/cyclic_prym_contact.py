"""Checks for the top-form extension criterion on the cubic quotient.

Run with assertions enabled. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations
from math import gcd

import sympy as sp

from small_denominator_bound import polynomial


def contract(i, form):
    return {tuple(b for b in e if b != i): (-1)**e.index(i)*c
            for e, c in form.items() if i in e}


def wedge_left(partials, form):
    out = {}
    for e, c in form.items():
        for i, a in enumerate(partials):
            if i in e:
                continue
            key = tuple(sorted((i, *e)))
            out[key] = out.get(key, 0) + (-1)**key.index(i)*a*c
    return out


def contractions():
    z = sp.symbols("u v T x y w")
    T = z[2]
    P = sum(c*sp.prod(a**m for a, m in zip(z, e)) for e, c in polynomial.items())/7
    F = [P.diff(a) for a in z]
    assert sp.expand(F[2]-3*T**2*(2*T**3+sp.Rational(5, 7)*(
        z[0]**3+z[0]*z[4]*z[5]+z[1]*z[3]*z[4]))) == 0
    linear = tuple(range(6))
    spatial = (0, 1, 3, 4, 5)

    def euler(indices):
        return {tuple(b for b in indices if b != i): (-1)**r*z[i]
                for r, i in enumerate(indices)}

    vol = euler(linear)
    ambient = euler(spatial)
    assert sp.expand(wedge_left(F, vol)[linear]-6*P) == 0
    for i in spatial:
        assert contract(2, contract(i, vol)) == contract(i, ambient)
    for i, j, k in combinations(linear, 3):
        # Contract dF wedge vol three times. The dF term drops on tangents.
        lhs = contract(k, contract(j, contract(i, {linear: 6*P})))
        rhs = wedge_left(F, contract(k, contract(j, contract(i, vol))))
        rhs = {e: -c for e, c in rhs.items()}
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            for e, value in contract(c, contract(b, vol)).items():
                rhs[e] = rhs.get(e, 0) + F[a]*value
        assert all(sp.expand(lhs.get(e, 0)-rhs.get(e, 0)) == 0
                   for e in lhs.keys() | rhs.keys())
    print("Spatial double contractions and 20 three-index identities verified")


def orders():
    for j in (1, 2):
        for m in (0, 1, 2, 3):
            e = 3//gcd(3, m)
            bound = j*m//3
            assert e*j*m % 3 == 0
            assert 0 <= e*(bound+1)-1-e*j*m//3 < e
            assert not m or m-1 >= bound
            assert 3*(bound+1)-j*m in (1, 2, 3)
            # Translating m by 3 adds j to the bound, without changing e.
            assert j*(m+3)//3 == bound+j and gcd(3, m+3) == gcd(3, m)
    print("Top differential order, logarithmic correction and lift independence verified")


def lines():
    b, h, t = sp.symbols("b h t")
    A = sp.Matrix(4, 4, sp.symbols("x:16"))
    A[0, 0] = b
    for col in range(1, 4):
        A[0, col] *= h
    assert sp.expand(A.det().subs(h, 0)-b*A[1:, 1:].det()) == 0
    Z = 9*(1+t**3)
    a, c, d, e = sp.symbols("a c d e")
    for extra in (0, e):
        Q = a+c*t+d*t**2+extra*t**3
        value = (d+(extra-a)*t-c*t**2)/27
        assert sp.rem(value*Z.diff(t)-Q, Z, t) == 0
    print("Marked Jacobian and normalized quadratic and cubic interpolation verified")


if __name__ == "__main__":
    contractions()
    orders()
    lines()
