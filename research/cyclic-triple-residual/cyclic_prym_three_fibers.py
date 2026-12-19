"""Three fibers and the split coefficient. Prepared with OpenAI Codex assistance."""

from pathlib import Path

import sympy as sp
import yaml

s, h, t = axes = sp.symbols("s h t")
fermat = h**6 - t**6 - 4 * s**6


def probes():
    record = (
        Path(__file__).resolve().parents[2] / "data" / "cyclic-triple-residual" / "instance.rec"
    )
    values = yaml.safe_load(record.read_text())
    u, v, T, x, y, w = spatial_and_T = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    F = sp.sympify(values["F"])
    assert sp.sympify(values["A"]) == u**3 * x**3
    L = sp.Rational(5, 7) * (u**3 + u * w * y + v * x * y)
    M = sum(a**6 for a in (u, v, x, y, w)) + sp.Rational(5, 7) * (
        u**3 * v * x * y + u**2 * w**2 * x * y + u * v * y**3 * w
    )
    C = 2 * T**3 + L
    assert sp.expand(F - M - T**3 * (T**3 + L)) == 0
    assert sp.expand(F.diff(T) - 3 * T**2 * C) == 0
    assert sp.expand(C**2 - 4 * F - (L**2 - 4 * M)) == 0
    cols = []
    tests = {
        1: [u * w, v * x, v * y],
        2: [w**3, y**3, x * y**2, x**2 * y, x**3, v**2 * y, v**2 * x, u * v * w],
    }
    for j, basis in tests.items():
        for Q in basis:
            for factor in (C, 2 * T**3):
                col = sp.Poly(T ** (2 - j) * factor * Q, *spatial_and_T).as_dict()
                for m in col:
                    assert max(m) <= 4 and sum(m) == 6 and (m[2] + 1) % 3 == (-j) % 3
                    assert (m[0] + 2 * m[5]) % 3 == 0 and sum(m[3:]) % 2 == 1
                cols.append(col)
    rows = sorted(set().union(*cols))
    assert sp.Matrix([[c.get(m, 0) for c in cols] for m in rows]).rank() == len(cols) == 22
    print("Spatial identity and 22 independent box inputs verified")


def splitting():
    z = {eps: (-(h**3) + eps * t**3) / 2 for eps in (1, -1)}
    assert sp.expand(4 * (z[1] * z[-1] - s**6) - fermat) == 0
    for v in z.values():
        assert sp.expand(4 * (v**2 + h**3 * v + s**6) + fermat) == 0
    a, b, c, R, D = sp.symbols("a b c R D")
    for j in (1, 2):
        for eps in (1, -1):
            # At S_eps, t^3 = eps h^3 mod s^6. Multiply the local cochain by t^3.
            local = t**3 * (b + eps * c) + D
            mu = s ** (2 * j) * a + t**3 * b + h**3 * c
            assert (
                sp.expand(local - (mu + D) - eps * c * (t**3 - eps * h**3) + s ** (2 * j) * a)
                == 0
            )
            assert sp.rem(h**3 * R - eps * t**3 * R, h**3 - eps * t**3, h) == 0
            # At t=0 the D data are -h^3 times the local twisted residue.
            assert sp.rem(local.subs(D, -(h**3) * R) - 2 * z[eps] * R, t**3, t) == 0
            # Generator in the eps summand has b+eps c vanishing to order 2j.
            assert sp.expand(2 * eps * (t**3 + eps * h**3) * z[eps] + fermat + 4 * s**6) == 0
    print("Two cube choices and the congruences at both supports verified")


def basis(n):
    for a in range(n + 1):
        for b in range(n + 1 - a):
            yield s**a * h**b * t ** (n - a - b)


def multiples(n, generators):
    return [
        sp.Poly(m * g, *axes)
        for g in generators
        for m in basis(n - int(sp.Poly(g, *axes).total_degree()))
    ]


def rank(n, columns):
    return sp.Matrix([[col.coeff_monomial(x) for col in columns] for x in basis(n)]).rank()


def test(j, sign):
    n = 7 + j
    I = [s**2, h**3 - sign * t**3]
    target = s * h**5 * t**2 if j == 1 else s**5 * h**2 * t**2
    witness = s * h**2 * t**2 * I[1] if j == 1 else target
    numer = multiples(n, I)
    denom = multiples(n, [p * q for p in (s ** (2 * j), h**3, t**3) for q in I])
    assert sp.expand(fermat - I[1] * (h**3 + sign * t**3) + 4 * s**4 * I[0]) == 0
    assert all(c.coeff_monomial(target) == 0 for c in denom + multiples(n, [fermat]))
    assert sp.Poly(witness, *axes).coeff_monomial(target) == 1
    assert sp.Poly(witness, *axes) in numer
    a, b = rank(n, denom), rank(n, numer)
    assert (a, b) == ((38, 39) if j == 1 else (48, 49))
    print(j, sign, "denominator and numerator ranks", a, b, "read", target)


if __name__ == "__main__":
    probes()
    splitting()
    for j in (1, 2):
        for sign in (1, -1):
            test(j, sign)
