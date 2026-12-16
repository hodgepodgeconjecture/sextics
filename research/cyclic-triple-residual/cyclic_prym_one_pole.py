"""Homogeneous residue transfer for all 67 box labels.

Requires the same packages as the graph calculations.
Prepared with OpenAI Codex assistance.
"""
from collections import Counter

import sympy as sp

from small_denominator_bound import monomials, polynomial, source, weight


def homogeneous_transfer():
    w, h, T, r, c, d = sp.symbols("w h T r c d")
    s, z, L, C, m, n = sp.symbols("s z L C m n")
    variables = (r, c, d, w, h, T)
    Z = (r*w**2*h, h**3, T, c*w**3, d*w**3, w*h**2)
    target = (r, c, d, w**6, h**3, T)
    k = sp.Rational(5, 7)
    spatial = {
        L: k*(r**3+r*d+c*d), C: 1,
        m: r**6+k*((r**3+r**2)*c*d+r*d**3), n: c**6+d**6,
        s: w**6, z: h**3
    }

    def mon(e):
        return sp.prod(x**i for x, i in zip(Z, e))

    F = T**6+L*s*z*T**3+z**6+C*s*z**4+m*s**2*z**2+n*s**3
    assert sp.expand(sum(q*mon(e) for e, q in polynomial.items())-7*F.subs(spatial)) == 0
    J = sp.Matrix(Z).jacobian(variables).det()
    J0 = sp.Matrix(target).jacobian(variables).det()
    assert J0 == 18*w**5*h**2
    assert sp.cancel((6*J/(w**3*h**3*J0))**2-1) == 0
    for xs, degrees in ((Z, [1]*6), (target, [0, 0, 0, 2, 1, 1])):
        for x, e in zip(xs, degrees):
            assert w*x.diff(w)+h*x.diff(h)+3*T*x.diff(T) == 3*e*x

    assert source == (3, 0, 0, 3, 0, 0)
    rows = Counter()
    for e in monomials(6):
        if max(e) > 4 or weight(e) not in [(0, 0, 1), (1, 0, 1)]:
            continue
        a, _, j, b, q, l = e
        i, rem = divmod(3+2*a+3*b+3*q+l, 6)
        assert not rem and 2*i+j <= 8
        N = s**i*T**j*z**(8-2*i-j)
        assert sp.expand(w**3*h**3*mon(e)-r**a*c**b*d**q*N.subs(spatial)) == 0
        if j in (0, 1):
            eta = z**(2-j)*T**j
            param = {1: C, 2: m, 3: n}[i]
        else:
            eta = {(1, 3): z**2, (2, 3): s, (1, 4): z*T}[i, j]
            param = L
        assert N == eta*F.diff(param)
        rows[i, j] += 1
    assert rows == {(1, 0): 2, (2, 0): 18, (3, 0): 13, (1, 3): 4, (2, 3): 4,
                    (1, 1): 4, (2, 1): 15, (3, 1): 4, (1, 4): 3}
    print("weighted volumes and 67 homogenized coefficient derivatives checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    homogeneous_transfer()
