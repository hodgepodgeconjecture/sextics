"""Polar forms and complete traces. Prepared with OpenAI Codex assistance."""

from itertools import product
from pathlib import Path

import sympy as sp
import yaml


def columns(polys, variables):
    values = [sp.Poly(p, *variables, domain=sp.QQ).as_dict() for p in polys]
    exponents = sorted(set().union(*values))
    return sp.Matrix([[d.get(m, 0) for d in values] for m in exponents])


def protected():
    data = Path(__file__).resolve().parents[2] / "data" / "cyclic-triple-residual"
    record = yaml.safe_load((data / "instance.rec").read_text())
    F, A = (sp.sympify(record[name]) for name in ("F", "A"))
    u, v, T, x, y, w = z = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    assert A == u**3 * x**3
    L = sp.Rational(5, 7) * (u**3 + u * w * y + v * x * y)
    M = sum(t**6 for t in (u, v, x, y, w)) + sp.Rational(5, 7) * (
        u**3 * v * x * y + u**2 * w**2 * x * y + u * v * y**3 * w
    )
    assert sp.expand(F - M - T**3 * (T**3 + L)) == 0
    labels = [
        m
        for m in product(range(5), repeat=6)
        if sum(m) == 6 and (m[0] - m[5]) % 3 == 0 and sum(m[3:]) % 2 and (m[2] + 1) % 3
    ]
    assert len(labels) == 67
    assert sum(m[2] % 3 == 1 for m in labels) == 26
    probes = [sp.prod(a**i for a, i in zip(z, m)) for m in labels]
    jac = [b * F.diff(a) for a in z for b in z]
    assert A in probes
    assert columns(jac + probes, z).rank() == 36 + 67
    for j in (1, 2):
        B = T ** (2 - j) * (2 * T**3 + L) * v**j * x
        assert set(sp.Poly(B, *z).monoms()) <= set(labels)
        assert sp.expand(3 * T**j * B - F.diff(T) * v**j * x) == 0
    print("Degree six: 36 gradient products and 67 inputs independent")
    return labels


def ratio():
    a, b, e, r, s = sp.symbols("a b e r s")
    M, L = a**3 * b**3 * e**6, -(a**3 + b**3) * e**3
    for T in (a * e, b * e):
        assert sp.expand(T**6 + T**3 * L + M) == 0
    for G in (M, L):
        for j in (1, 2):
            assert G.subs({a: r, b: 1}).diff(r, j).subs(r, 0) == 0
    for j in (1, 2):
        p = sp.symbols("p:3")
        h = sum(p[i] * r**i for i in range(j))
        assert sp.residue(h / r**j, r, 0) == p[j - 1]
        assert sp.expand((h / r**j).subs(r, 1 / s) / s**2).coeff(s, -1) == p[j - 1]
    print("Both roots, stationary low jets and complementary residues checked")


def polar():
    # In affine coordinates F and D are the first two parameters,
    # the next three run on the source. Contract before restricting.
    s, B = sp.symbols("s B", nonzero=True)
    A, C = sp.symbols("A C")
    a, b = sp.Matrix([s * B, A, 1, 2, 3]), sp.Matrix([B, C, 5, 7, 11])
    volume = sp.Matrix.hstack(b, a, *list(sp.eye(5)[:, j] for j in (2, 3, 4)))
    assert sp.cancel(volume.det() / B**2 - (A - s * C) / B) == 0
    P, Q, t = sp.symbols("P Q t")
    assert sp.cancel((P / Q - t) ** -1 / Q**2 - 1 / ((P - t * Q) * Q)) == 0
    print("Contraction and change of residue parameter checked")


def join(labels):
    l, t, A, B, C, D = sp.symbols("l t A B C D")
    g = 6 * (l**5 * (A - t * C) + B - t * D)
    lam5 = (t * D - B) / (A - t * C)
    assert sp.cancel(g.subs(l**5, lam5)) == 0
    mult = sp.zeros(5)
    for i in range(4):
        mult[i + 1, i] = 1
    mult[0, 4] = lam5
    assert (mult**5 - lam5 * sp.eye(5)).applyfunc(sp.cancel) == sp.zeros(5)
    for d in range(7):
        weight = sp.cancel(l ** (d - 4) * 6 * l**5 * (A - t * C) / g.diff(l))
        assert weight == l ** (d - 3) / 5
        assert sp.cancel(sp.trace(mult ** (d - 3)) / 5) == int(d == 3)
    assert tuple(sum(sum(m[:3]) == d for m in labels) for d in (1, 3, 5)) == (21, 30, 16)
    cubics = [m for m in product(range(4), repeat=3) if sum(m) == 3]
    assert len(cubics) ** 2 == 100
    # The output space for all monomials of bidegree (3,3) is the
    # tensor product of the two spaces of plane cubics.
    assert len({m[:3] + m[3:] for m in labels if m[:3] in cubics and m[3:] in cubics}) == 30
    print("Full five-root join trace: 100 cubic products, 30 of the 67 labels")


if __name__ == "__main__":
    labels = protected()
    ratio()
    polar()
    join(labels)
