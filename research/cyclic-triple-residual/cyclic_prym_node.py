"""Check the free orbit of ordinary double points and thickness one.

Python 3.10+, python-flint 0.9, SymPy, NumPy and PyYAML, assertions enabled.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations
from math import isqrt, prod

import flint as fl
import sympy as sp

from small_denominator_bound import polynomial, source, units, weight


p = 209306897
ring = fl.nmod_mpoly_ctx.get(("s", "b"), p)
axes = range(6)
mixed = [(3, 0, 3, 0, 0, 0), (1, 0, 3, 0, 1, 1),
         (0, 1, 3, 1, 1, 0), (3, 1, 0, 1, 1, 0),
         (2, 0, 0, 1, 1, 2), (1, 1, 0, 0, 3, 1)]
pure = [tuple(6*i for i in u) for u in units]


def inv(z):
    return pow(z, -1, p)


def eliminate(g, h):
    raw = g.resultant(h, 1).to_dict()
    assert raw and all(j == 0 for i, j in raw)
    a = [0]*(1+max(i for i, j in raw))
    for (i, _), c in raw.items():
        a[i] = int(c)
    return fl.nmod_poly(a, p)


def boundary():
    count = [0]*4
    for n in range(1, 6):
        for S in combinations(axes, n):
            kept = [e for e in mixed if not any(e[i] for i in axes if i not in S)]
            if any(not any(e[i] for e in kept) for i in S):
                count[0] += 1
                continue
            count[len(kept)] += 1
            t = [ring.constant(1), *ring.gens()][:len(kept)]
            powers = {i: (-5*inv(42) % p)*sum(e[i]*a for e, a in zip(kept, t))
                      for i in S}
            eq = [a**6-prod(powers[i]**e[i] for i in S)
                  for e, a in zip(kept, t)]
            if len(kept) == 1:
                assert eq[0] and sum(eq[0].degrees()) == 0
            elif len(kept) == 2:
                assert eq[0].gcd(eq[1]) == ring.constant(1)
            else:
                g, h, k = eq
                assert eliminate(g, h).gcd(eliminate(g, k)) == fl.nmod_poly([1], p)
    assert count == [52, 5, 1, 4]
    print("Proper coordinate supports ruled out", count)


def torus():
    s, b = ring.gens()
    a = s-b
    c = (-14*inv(5) % p)-s
    u = (-42*inv(5) % p)*a**2-b-3*a*(c+1)
    w = a**2+(5*inv(14) % p)*a*(c+1)
    r = a**2*w
    e = inv(5)*((42*inv(5) % p)*b**6+r*(b+(a+1)*c+3*u))
    h = r*u-2*e
    x = (-5*inv(42) % p)*(r*(1+a)*c+e)
    v = (-5*inv(42) % p)*(r*(1+a)*c+h)
    eq = [e*h-r**2*b**3*c, x*v*b**6-r**3*c**6, e**6-x*b**6*r**6]
    d = eliminate(eq[0], eq[1]).gcd(eliminate(eq[0], eq[2]))
    z = fl.nmod_poly([0, 1], p)
    assert d == z**108*(z-1)**36*(z+14*inv(5) % p)**6*(z-81454705)

    def specialize(f, value):
        co = [0]*(1+int(f.degrees()[1]))
        for (i, j), coeff in f.to_dict().items():
            co[j] = (co[j]+pow(value, i, p)*int(coeff)) % p
        return fl.nmod_poly(co, p)

    for value, expected in ((0, z**6), (1, z**2), (81454705, z-34313864)):
        f, g, l = (specialize(t, value) for t in eq)
        assert f.gcd(g).gcd(l) == expected
    sv, bv = 81454705, 34313864
    av, cv, rv, ev = [int(specialize(f, sv)(bv)) for f in (a, c, r, e)]
    ev = ev*inv(rv) % p
    yv = pow(bv, 6, p)*inv(rv) % p
    values = av, bv, cv, ev, yv
    assert values == (47140841, 34313864, 2268051, 28839175, 83847592)
    print("Only possible torus invariants", values)
    return values


def lift(a, b, c, e, y):
    # A unit lift in monomial coordinates. All of 7F is invariant.
    mod = p*p
    x = e**6*y*pow(b**12, -1, mod) % mod
    w = b**6*pow(a*a*y, -1, mod) % mod
    v = c**6*pow(x*y, -1, mod) % mod
    h = b**3*c*pow(e, -1, mod) % mod
    vals = [a*a, v, 1, x, y, w, a, b, c, a*c, e, h]
    mat = sp.Matrix(pure+mixed)
    five = [0, 1, 3, 4, 5]
    indices = [6, 7, 8, 10, 4]
    change = mat.extract(indices, five)
    assert abs(change.det()) == 18
    exponents = mat[:, five]*change.inv()
    assert all(q.is_Integer for q in exponents)
    for row, value in zip(exponents.tolist(), vals):
        assert prod(pow(vals[j], int(q), mod) for j, q in zip(indices, row)) % mod == value % mod
    coeffs = sp.diag(*(polynomial[m]*t for m, t in zip(pure+mixed, vals)))
    assert all(u % p == 0 for u in mat.T*coeffs*sp.ones(12, 1))
    H = mat[:, five].T*coeffs*mat[:, five]
    det = int((H % p).det()) % p
    factor, rem = divmod(int(coeffs.trace()) % mod, p)
    assert (det, factor, rem) == (25725008, 134723294, 0)
    print("Orbit 18, log Hessian determinant", det, "and (7F)/p", factor, "mod", p)


if __name__ == "__main__":
    assert all(p % i for i in range(2, isqrt(p)+1))
    assert source == (3, 0, 0, 3, 0, 0)
    assert polynomial == {m: 7 if m in pure else 5 for m in pure+mixed}
    assert all(weight(m) == (0, 0, 0) for m in polynomial)
    boundary()
    lift(*torus())
