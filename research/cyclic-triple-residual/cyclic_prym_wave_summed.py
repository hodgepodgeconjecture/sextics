"""Finite identities for cyclic-prym-wave-summed.md.

Uses SymPy. Prepared with OpenAI Codex assistance.
"""

import sympy as sp


def conjugate_poles():
    h, t, u, v = sp.symbols("h t u v")
    s, a = 1 - h, 1 - 1 / h
    c = 2 - h - 1 / h
    den = 1 - c * t + c * t**2
    assert (
        sp.cancel(u / (1 - s * t) + v / (1 - a * t) - (u + v - t * (a * u + s * v)) / den) == 0
    )
    assert sp.cancel(c**2 - 4 * c - (h - 1 / h) ** 2) == 0
    r = sp.Symbol("r")
    Q = sp.Rational

    def step(i, n):
        return (n + Q(1, 2)) / (n + Q(1, 2) + Q(i + 1, 3))

    assert sp.cancel(step(-3, r) - step(1, -1 - r)) == 0
    assert sp.cancel(step(0, r) / step(0, -1 - r) - (r + Q(1, 6)) / (r + Q(5, 6))) == 0
    for n in range(1, 18):
        val = sum(
            (-1) ** j * sp.binomial(n, j) * sp.rf(Q(1, 6), j) / sp.rf(Q(5, 6), j)
            for j in range(n + 1)
        )
        assert val == sp.rf(Q(2, 3), n) / sp.rf(Q(5, 6), n) != 0
    print("Two conjugate poles, matching and unmatched steps, 17 positive moments")


def algebraic_series():
    r, h, z = sp.symbols("r h z")
    X, Y = 2 * r / (1 + r * r), (1 - r * r) / (1 + r * r)
    assert sp.cancel(X**2 + Y**2 - 1) == 0
    assert sp.cancel(r * sp.diff(X, r) / Y - X) == 0
    for n in range(1, 18):
        # X^(1-n) is Laurent. The constant coefficient gives the residue.
        coeff = sp.expand(n * ((1 + r**2) / (2 * r)) ** (n - 1)).coeff(r, 0)
        assert coeff == (n * sp.binomial(n - 1, n // 2) / 2 ** (n - 1) if n % 2 else 0)
    t, y = 2 * z / (1 + z * z), (1 - z * z) / (1 + z * z)
    I = sp.I
    L = z * (1 / z - 1 / (z - I))
    assert sp.cancel((1 - t**2) - y**2) == 0
    assert (
        sp.cancel(L * t / y**3 + I * 2 * z * (1 + z * z) ** 2 / ((z - I) * (1 - z * z) ** 3))
        == 0
    )
    # At the artificial pole z=i the moving-pole factor cancels the pole of L.
    assert sp.cancel(L / (1 - h * t)).subs(z, I).simplify() == I / h
    assert sp.limit(L / (1 - h * t), z, sp.oo) == 0
    assert sp.limit(L / (1 - h * t), z, 0) == 1
    print("Nonrational series, 17 residues and three parameter values checked")


def homogeneous():
    u, v, T, x, y, w = sp.symbols("u v T x y w")
    k = sp.Rational(5, 7)
    variables = (u, v, T, x, y, w)
    mix = (
        u**3 * v * x * y,
        u**3 * T**3,
        u**2 * x * y * w**2,
        u * v * y**3 * w,
        u * y * w * T**3,
        v * x * y * T**3,
    )

    def E(f):
        return (T * sp.diff(f, T) + w * sp.diff(f, w)) / 6

    A = T * y**2 * w**3
    H = w**6
    F0 = sum(t**6 for t in variables)
    F = F0 + k * sum(mix)
    assert E(A) + A / 3 == A and E(H) == H
    assert sp.cancel(E(F0) / H - 1 - T**6 / H) == 0
    assert sp.cancel(E(E(F0) / H)) == 0
    s = E(F) / H
    assert (
        sp.cancel(E(s) + k * sum(b * m for b, m in zip((0, 9, 8, 5, 8, 9), mix)) / (36 * H)) == 0
    )
    S, B, C, t = sp.symbols("S B C t")

    def deriv(f):
        # C=F/H
        return B * sp.diff(f, S) + (S - C) * sp.diff(f, C)

    def cartan(f):
        return C * deriv(f) - S * f

    g = 1 / (1 - S * t) - C * B * t**2 / (1 - S * t) ** 2
    assert sp.cancel(g - 1 - cartan(-t / (1 - S * t))) == 0
    assert sp.limit(g, t, sp.oo) == -B * C / S**2
    assert sp.cancel(cartan(-1 / S) - 1 - B * C / S**2) == 0
    print("Protected scaling defect 0 9 8 5 8 9 and both endpoints checked")


if __name__ == "__main__":
    conjugate_poles()
    algebraic_series()
    homogeneous()
