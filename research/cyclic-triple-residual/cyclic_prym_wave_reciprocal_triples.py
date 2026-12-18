"""Moving reciprocal triples at the four critical points.

Python 3.10+, SymPy and python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations
import sympy as sp
from flint import nmod, nmod_mat
from cyclic_prym_wave_triples import g, k, p, poly
from cyclic_prym_wave_triple_boundary import invariants, velocity

z = g
w = z * z - 4
crit = 343 * z**4 - 2709 * z**2 + 3078


def symbolic():
    Z = sp.Symbol("Z")
    K = sp.Rational(5, 7)
    W = Z**2 - 4
    Q = -6 * Z * (W + 2 * K) / (4 * (W + K**2))
    assert (
        sp.cancel(
            sp.diff(Q, Z) + 21 * (343 * Z**4 - 2709 * Z**2 + 3078) / (2 * (49 * Z**2 - 171) ** 2)
        )
        == 0
    )
    x, y, h = sp.symbols("x y h")
    a, b, c = sp.symbols("a b c")
    D = x + y + h
    P = x * y + y * h + x * h
    C = 4 * x * y * h * D - P**2

    def diff(f):
        return sum(v * sp.diff(f, u) for v, u in zip((a, b, c), (x, y, h)))

    val = (
        h**2 * (y * a - x * b)
        + y**2 * (h * a - x * c)
        - x * (y - h) * ((y - h) * a - (x - h) * b + (x - y) * c) / 3
    )
    assert (
        sp.expand((2 * D * x - P) * val - D * C * a + x * (diff(C) * D - C * diff(D)) / 3) == 0
    )
    print("Critical polynomial and elliptic velocities verified")


def inv(u):
    d, v, _ = u.xgcd(crit)
    assert d == 1
    return v % crit


def rank(rows):
    # Restriction of scalars from the four-point algebra.
    return nmod_mat(
        [
            [int((entry * z**j % crit)[a]) for entry in row for a in range(4)]
            for row in rows
            for j in range(4)
        ],
        p,
    ).rank()


def velocities(S, q, d):
    X = [1 + q * i for i in S]
    D = sum(X)
    P = sum(x * y for x, y in combinations(X, 2))
    V = X[0] * X[1] * X[2]
    dD = poly([0]) + sum(d)
    dP = sum(a * (D - x) for a, x in zip(d, X))
    dV = sum(a * V * inv(x) for a, x in zip(d, X))
    C = 4 * V * D - P * P
    dC = 4 * (dV * D + V * dD) - 2 * P * dP
    ell = (dC * inv(C) - dD * inv(D)) / 6 % crit
    return [D * C * (a - 2 * x * ell) * inv(2 * D * x - P) % crit for a, x in zip(d, X)], ell


def check():
    assert crit.gcd(crit.derivative()) == 1
    q = -6 * z * (w + 2 * k) * inv(4 * (w + k * k)) % crit
    inv(z * w * (w + 2 * k) * q * (q**6 + 1))
    roots = [nmod(i, p) for i in range(p) if pow(i, 6, p) == p - 1]
    assert len(roots) == 6
    odd, even = [], []
    for S in combinations(roots, 3):
        _, _, _, D, C = invariants(*S, g)
        assert C.degree() == 3 + D.degree() and C.gcd(C.derivative()) == 1 and C.gcd(D) == 1
        P1, _ = velocities(S, q, S)
        assert P1 == [velocity(i, *[j for j in S if j != i], q) % crit for i in S]
        d = [-2 * i * (1 + q * i) for i in S]
        P2, ell = velocities(S, q, d)
        assert not sum(P2) % crit
        row = [poly([]) for _ in roots]
        for i, v in zip(S, P2):
            row[roots.index(i)] = v
        odd.append(row)
        U = [poly([sum(i**a for i in S)]) for a in (1, 2, 3)]
        even.append(U[:2] + [U[j + 1] + ell * U[j] for j in (0, 1)])
    assert rank(odd) == 20 and rank(even) == 16
    print("Four simple points, all required units, ranks 5 and 4 at each")


if __name__ == "__main__":
    symbolic()
    check()
