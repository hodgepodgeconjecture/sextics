"""Simultaneous interpolation at the six slopes of the wave curve.

Python 3.10+, SymPy and python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import sympy as sp
from flint import nmod, nmod_mat
from cyclic_prym_wave_triples import elimination, g, initialize, k, p, poly


def invariants(i, j, h, q):
    T, P, V = i + j + h, i * j + i * h + j * h, i * j * h
    D = 3 + q * T
    C = 4 * (1 + q**3 * V) * D - (3 - q * q * P) ** 2
    return T, P, V, D, C


def velocity(i, j, h, q):
    return (i - j) * (1 + q * h) ** 2 + (i - h) * (1 + q * j) ** 2


def weights(T, P, V, q):
    return (
        -T * (T**2 - 4 * P) / 1620,
        T * (1 + 2 * V**2) / 324,
        -(45 * T * P - 249 * V + q * (-42 * T**4 + 340 * T * V)) / 198288,
    )


def symbolic():
    i, j, h, q = sp.symbols("i j h q")
    T, P, V, D, C = invariants(i, j, h, q)
    E = sp.diff(C, q) * D - C * T
    gb = 6 - 2 * q * q * P
    # Multiply dU/V by 3*g0*C*D*(b0+g0*q*i)/r, then by g0.
    assert (
        sp.expand(
            4 * D * (3 * D * C * i - (1 + q * i) * E)
            - 6 * D * (gb + 4 * D * q * i) * velocity(i, j, h, q)
        )
        == 0
    )
    c3, c1, h0 = weights(T, P, V, q)

    def mu(n):
        return 6 * int(n % 6 == 0) - 1

    def other_two(f):
        # Ordered pairs of distinct sixth roots of +1 different from 1.
        f = f.subs({j: i * j, h: i * h}) * (i - i * j) * (1 + q * i * h) ** 2
        total = sum(c * (mu(a) * mu(b) - mu(a + b)) for (a, b), c in sp.Poly(f, j, h).terms())
        return sp.rem(sp.expand(54 * total), i**6 + 1, i)

    assert other_two(c3) == -(i**4)
    assert other_two(c1) == -(i**2)

    def roots(n):
        return 6 * (-1) ** (n // 6) if n % 6 == 0 else 0

    def triples(f):
        # Three distinct sixth roots of -1, summed without ordering.
        return sp.expand(
            sum(
                c
                * (
                    roots(a) * roots(b) * roots(d)
                    - roots(a + b) * roots(d)
                    - roots(a + d) * roots(b)
                    - roots(b + d) * roots(a)
                    + 2 * roots(a + b + d)
                )
                for (a, b, d), c in sp.Poly(f, i, j, h).terms()
            )
            / 6
        )

    for u, ans in ((T, 0), (T**2 - 2 * P, -1)):
        assert triples(u * D * C * h0) == 0
        assert triples(6 * u * E * h0) == ans
    print("Elliptic velocity, both six-slope sums and four logarithmic sums verified")


def ranks():
    roots = [nmod(x, p) for x in range(p) if pow(x, 6, p) == p - 1]
    assert len(roots) == 6
    slopes, logs = [], []
    for S in combinations(roots, 3):
        columns = []
        for i in roots:
            if i in S:
                j, h = (x for x in S if x != i)
                v = velocity(i, j, h, g)
            else:
                v = poly([])
            columns.extend(v[t] for t in range(3))
        slopes.append(columns)
        T, P, V, D, C = invariants(*S, g)
        ell = (C.derivative()(1) / C(1) - T / D(1)) / 6
        logs.append([T, T * T - 2 * P, ell * T, ell * (T * T - 2 * P)])
    assert nmod_mat(slopes, p).rank() == 15
    assert nmod_mat(logs, p).rank() == 4
    print("Slope rank 15, logarithmic rank 4")


def pole():
    x, z, a = [nmod(v, p) for v in (2, 3, 1)]
    R, _, _, H = elimination(x, z, a)
    W6 = H * initialize(x, z, a)[-1] / (z * z)
    assert R.gcd(W6 - 66) == g - 739
    assert R.gcd(W6 - 67) == 1
    print("Unique pole at 66 and no pole at 67 in the test fiber")


def fiber():
    # Independent specialization of the regularity equations and limits.
    z, a, q, g0, r = [nmod(x, p) for x in (3, 898, 1, 344, 106)]
    w = z * z - 4
    assert q == 6 * a * z * (w + 2 * k) / (w - 4 * a * k * k)
    S = [nmod(x, p) for x in (160, 469, 700)]
    T, P, V, D, C = invariants(*S, g)
    b0 = (6 - 2 * q * q * P) / g0
    ell = (C.derivative()(q) / C(q) - T / D(q)) / 6
    assert g0 * g0 == 4 * D(q) and r**6 == C(q) / (27 * D(q))
    G = 27 * z * z
    v = g
    p0 = v**6 + 1
    i = k * k * (1 + q * v)
    j = G * p0
    delta = -j * j
    vertical = 2 * i * j.derivative() - 3 * j * i.derivative()
    horizontal = (-6 * k * j, -3 * v * j, 2 * i * v**2)

    def constraints(Pf, B):
        f = Pf + j * B
        d = f * vertical % delta
        rows = [d[t] for t in range(9, 12)] + [(f * A % delta)[11] for A in horizontal]
        slots = [Pf[t] for t in range(4)] + [(i * B % p0)[t] for t in (1, 2)]
        return rows + slots

    zero = poly([])
    matrix = nmod_mat(
        [constraints(v**d, zero) for d in range(6)]
        + [constraints(zero, v**d) for d in range(6)],
        p,
    )
    assert matrix.rank() == 12
    for t in range(4):
        assert ((-(v ** (3 + t)) * j % delta)[11] / (9 * G)) == -nmod(int(t == 2), p) / 9
    d, inv, _ = (1 + q * v).xgcd(p0)
    assert d == 1
    for h in (1, 2):
        B = (v**h * inv) % p0
        assert not any(constraints(zero, B)[:6])
        assert ((2 * k * i * v**3 * j * B % delta)[11] / (9 * G)) == 2 * k**3 * int(h == 2) / 9
        for xi in S:
            u = 1 + q * xi
            t = b0 + g0 * q * xi
            assert 4 * u**3 - t * t == 27 * r**6
            eta = r * (xi - 2 * u * ell) / t
            # dlog s, dq, dz. Reduce the numerator before restricting.
            for A, direct, expected in (
                (-6 * i * j, 0, 1),
                (-3 * k**2 * v * j, eta, ell),
                (4 * i * j / z, 0, -2 / (3 * z)),
            ):
                quotient = (j * B * A) // delta
                value = k**3 * t * B(xi) * direct - k * r * quotient(xi) / 3
                assert value == -2 * k**3 * r * xi**h * expected
    print("Frame rank 12, target values and two reduced differential limits verified")


if __name__ == "__main__":
    symbolic()
    ranks()
    fiber()
    pole()
