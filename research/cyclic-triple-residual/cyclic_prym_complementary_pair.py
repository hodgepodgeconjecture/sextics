"""Complementary pairs, the spatial trace and a Fermat family. OpenAI Codex assistance."""

from collections import defaultdict

import sympy as sp


def identities():
    a, q, T, V, t, w, L = sp.symbols("a q T V t w L")
    # Two reciprocal sums and the return through three partners
    for j in (1, 2):
        numerator = a if j == 1 else a**2 - 2 * q
        assert (numerator.subs({a: T + V, q: T * V}) - (T**j + V**j)).expand() == 0
        assert sp.rem(sum(w ** (i * j) for i in range(3)), w**2 + w + 1, w) == 0

    # Entire cubic trace
    roots = sp.Matrix([[0, 0, -L], [1, 0, 3 * q], [0, 1, 0]])
    assert roots.charpoly(t).as_expr() == t**3 - 3 * q * t + L
    assert roots.trace() == (roots**2 - 2 * q * sp.eye(3)).trace() == 0

    f = T**2 - a * T + q
    g = T**4 + a * T**3 + (a**2 - q) * T**2 + a * q * T + q**2
    h = L + a**3 - 3 * a * q
    assert sp.expand(f * g + h * T**3 - (T**6 + L * T**3 + q**3)) == 0
    jac = sp.Matrix([h, f]).jacobian([a, q]).det()
    assert sp.rem(jac - 3 * (a - T) ** 2, f, T) == 0
    assert sp.rem(g - 3 * T**2 * (a**2 - q), f, T) == 0
    for j in (1, 2):
        P = T ** (2 - j) * (2 * T**3 + 3 * a * q - a**3)
        coefficient = sp.rem(jac * P, f, T).expand().coeff(T)
        target = 3 * (a**2 - q) * (a * q if j == 1 else a**2 - 2 * q)
        assert (coefficient - target).expand() == 0
    print("Reciprocal traces, return, quadratic presentation and both probes verified")


def determinant_coefficient(rows, variables, target, p):
    """Compute only terms that divide the target. Include every permutation."""
    n = len(variables)
    assert len(rows) == n and all(len(r) == n for r in rows)
    values = {0: {(0,) * n: 1}}
    for row in rows:
        next_values = defaultdict(lambda: defaultdict(int))
        for j, entry in enumerate(row):
            if entry == 0:
                continue
            terms = sp.Poly(entry, *variables, modulus=p).terms()
            for mask, coeffs in values.items():
                if mask & (1 << j):
                    continue
                sign = (-1) ** ((mask >> (j + 1)).bit_count())
                out = next_values[mask | (1 << j)]
                for x, c in coeffs.items():
                    for y, d in terms:
                        m = tuple(i + k for i, k in zip(x, y))
                        if all(i <= k for i, k in zip(m, target)):
                            out[m] = (out[m] + sign * c * int(d)) % p
        values = next_values
    return values[(1 << n) - 1][target]


def test(p, mu, A, D, w):
    """Independent check by direct differentiation of all eight Koszul slots."""
    assert pow(mu, 6, p) == p - 1 and pow(A, 6, p) == 81 and pow(D, 3, p) == 2
    assert pow(w, 3, p) == 1 and w != 1
    z0, z1, x, y, z, T, s, c = variables = sp.symbols("z0 z1 x y z T s c")
    inv2 = pow(2, -1, p)
    # s is the first root. The plane parameter is 1+c at the center.
    # Linear jets of the other two roots and of the quadratic scale.
    r = [b + (3 * inv2 % p) * s + (b * inv2 % p) * c for b in (1, w)]
    scale = D - (D * (1 + w**2) * inv2 % p) * s
    a = A * (z - s * x)
    q = a**2 * pow(3, -1, p) + scale * (z - r[0] * x) * (z - r[1] * x)
    h = a**3 - 3 * a * q
    rhs = (1 + (1 + c) ** 6) * x**6 + z**6 - q**3

    def center(f):
        return f.subs({s: 0, c: 0})

    def divide(f):
        f = sp.Poly(f, z, x, modulus=p)
        quotient, remainder = f.div(sp.Poly(center(h), z, x, modulus=p))
        assert remainder.is_zero
        return quotient.as_expr()

    i0 = divide(center(rhs))
    i = i0 + sum(v * divide(center((rhs - h * i0).diff(v))) for v in (s, c))
    # The exact quotient and both derivatives are checked by the three divisions.
    d1 = z1 - mu * z0
    e1 = sum((mu * z0) ** j * z1 ** (5 - j) for j in range(6))
    d2 = y - (1 + c) * x
    e2 = sum(((1 + c) * x) ** j * y ** (5 - j) for j in range(6))
    f = T**2 - a * T + q
    g = T**4 + a * T**3 + (a**2 - q) * T**2 + a * q * T + q**2
    fields = [d1, e1, d2, e2, h, i + T**3, f, g]
    rows = [[center(field.diff(v)) for v in variables] for field in fields]
    for j, v in enumerate(variables):
        derivative = sum(rows[l][j] * center(fields[l ^ 1]) for l in range(8))
        expected = 6 * v**5 if j < 6 else 0
        assert sp.Poly(derivative - expected, *variables, modulus=p).is_zero

    # Multiply by z0^4 x^2 and read the Fermat socle.
    value = determinant_coefficient(rows, variables, (0, 4, 2, 4, 4, 4, 0, 0), p)
    assert value
    J = a.diff(s) * q.diff(c) - a.diff(c) * q.diff(s)
    small = sp.Poly(center(-a * J * x**2), z, x, modulus=p)
    rem = small.rem(sp.Poly(center(h), z, x, modulus=p))
    coefficient = int(rem.coeff_monomial(z**2 * x**4)) % p
    assert coefficient == -(A**2) * D * inv2 * (1 + w) % p != 0
    assert (value * mu**5 * A * D - 1296 * coefficient) % p == 0
    print(p, "spatial coefficient and full determinant", coefficient, value)


if __name__ == "__main__":
    identities()
    test(997, 91, 100, 114, 304)
    test(1021, 171, 220, 159, 368)
    test(1093, 241, 27, 206, 151)
