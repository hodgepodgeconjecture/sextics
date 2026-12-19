"""A missing direction in the surface periods. Prepared with OpenAI Codex assistance."""

from functools import cache
from itertools import product
from math import factorial
from pathlib import Path

import sympy as sp
import yaml

u, v, T, x, y, w, s, t = sp.symbols("u v T x y w s t")
X = (u, v, T, x, y, w)
k = sp.Rational(5, 7)
A = u**3 * x**3
pure = sum(a**6 for a in X)
mixed = [
    T**3 * u**3,
    T**3 * u * w * y,
    T**3 * v * x * y,
    u**3 * v * x * y,
    u**2 * w**2 * x * y,
    u * v * y**3 * w,
]
F = pure + k * sum(mixed)
central = u**6 + v**6 + T**6 + w**6 + k * u**3 * T**3
box = [
    m
    for m in product(range(5), repeat=4)
    if sum(m) in (2, 8, 14) and (m[0] - m[3]) % 3 == 0 and m[2] % 3 == 1
]


def setup():
    path = Path(__file__).resolve().parents[2] / "data/cyclic-triple-residual/instance.rec"
    rec = yaml.safe_load(path.read_text())
    data = dict(zip(sp.symbols("X0 X1 X2 Y0 Y1 Y2"), X))
    assert sp.expand(sp.sympify(rec["F"]).subs(data) - F) == 0
    assert sp.sympify(rec["A"]).subs(data) == A and rec["q"] == 1
    assert len(box) == 14 and [sum(sum(m) == d for m in box) for d in (2, 8, 14)] == [1, 11, 2]


def move(m, i, r):
    return m[:i] + (m[i] + r,) + m[i + 1 :]


@cache
def reduce_term(m, reverse):
    # The normalized symbol for m uses q! at pole order q+1.
    assert (sum(m) - 2) % 6 == 0 and min(m) >= 0
    order = (2, 0, 3, 1) if reverse else (1, 3, 0, 2)
    for i in order:
        if m[i] < 5:
            continue

        def tail(n, j):
            if n[j] == 5:
                return sp.zeros(1, len(box))
            return sp.Rational(n[j] - 5, 6) * reduce_term(move(n, j, -6), reverse)

        r = tail(m, i)
        if i in (1, 3):
            return r
        j = 2 - i
        n = move(move(m, i, -3), j, 3)
        if n[j] < 5:
            return r - k * reduce_term(n, reverse) / 2
        return (r - k * tail(n, j) / 2) / (1 - k * k / 4)
    return sp.eye(len(box))[box.index(m), :]


def taylor(n, diagonal):
    pol = sp.Poly(F.subs({x: s * v, y: t * v}) - central, s, t, u, v, T, w)
    if diagonal:
        pol = sp.Poly(pol.as_expr().subs(t, s), s, t, u, v, T, w)
    assert all(sum(m[:2]) >= 1 for m, c in pol.terms())
    D = sp.Poly(T * v, *pol.gens, domain=sp.QQ)
    rows = {}
    for q in range(n + 1):
        for m, c in D.terms():
            a = m[:2]
            assert sum(m[2:]) == 2 + 6 * q
            r = reduce_term(m[2:], False)
            assert r == reduce_term(m[2:], True)
            if a not in rows:
                rows[a] = sp.zeros(1, len(box))
            rows[a] += (-1) ** q * c * r / factorial(q)
        D = sp.Poly.from_dict(
            {m: c for m, c in (D * pol).terms() if sum(m[:2]) <= n}, pol.gens, domain=sp.QQ
        )
    idx = sorted(rows, key=lambda m: (sum(m), m))
    mat = sp.Matrix.vstack(*(rows[i] for i in idx))
    piv = mat.T.rref()[1]
    assert len(piv) == 14
    chosen = [idx[j] for j in piv]
    d = mat[list(piv), :].det(method="domain-ge")
    p = 1009
    num, den = d.as_numer_denom()
    residue = int(num) * pow(int(den), -1, p) % p
    print("Orders", chosen, "determinant modulo", p, residue)
    return chosen, residue


def signs(n):
    return [m for m in product(range(5), repeat=n) if (m[0] - m[1]) % 6 == 3]


def comparison():
    for a, b, omitted in [(u, w, (0, 3)), (x, y, (1, 5)), (v, x, (4, 5))]:
        pair = (X.index(a), X.index(b))

        def char(m, pair=pair):
            i, j = pair
            return (m[i] - m[j]) % 6

        assert (
            tuple(i for i, f in enumerate(mixed) if char(sp.Poly(f, *X).monoms()[0])) == omitted
        )
        assert char(sp.Poly(A, *X).monoms()[0]) == 3
    B = signs(4)
    assert all(sum(m) == 8 for m in B if sum(m) % 6 == 2)
    assert sum(sum(m) == 8 for m in B) == 16
    D = signs(6)
    top = [m for m in D if sum(m) == 6]
    mid = [m for m in D if sum(m) == 12]
    assert [sum(sum(m) == j for m in D) for j in range(0, 25, 6)] == [0, 48, 320, 48, 0]
    for m in mid:
        assert any(all(a <= b for a, b in zip(n, m)) for n in top)
    for i in range(13):
        for j in range(13 - i):
            if (i - j) % 6 == 3:
                a, b = max(i, j), min(i, j)
                assert (a >= 3 and 12 - i - j >= 3) or (a >= 4 and b >= 1 and 12 - i - j >= 1)
    print("Opposite weights. Surface rank 16, fourfold ranks 48 320 48")


if __name__ == "__main__":
    setup()
    comparison()
    I, r = taylor(6, False)
    assert [sum(i + j <= m for i, j in I) for m in range(7)] == [1, 2, 4, 6, 8, 11, 14]
    assert r == 9
    J, r = taylor(14, True)
    assert J == [(i, 0) for i in range(13)] + [(14, 0)] and r == 787
