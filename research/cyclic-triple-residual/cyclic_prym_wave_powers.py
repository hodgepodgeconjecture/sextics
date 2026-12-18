"""Polynomial power tests for cyclic-prym-wave-powers.md.

Uses SymPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod, nmod_mat

from cyclic_prym_wave_one_polynomial import B, U, Q, x, poly, P, val, zero


def fit(n, length, determinant, following):
    """Kill the indicated block in the 11-dimensional polynomial quotient."""
    F = 1 + Q * (U ** (n - 12) + poly(x) - 1)
    assert F.gcd(F.derivative()) == 1

    def exact(t):
        return Q * t.derivative() + Q.derivative() * t * (nmod(5, P) / 6)

    width = 11 * length
    high = (length + 1) * n + width + 12
    assert high < P
    mon = [U**i for i in range(high + 1)]
    basis = mon[:11]

    def reduce_poly(f):
        result = zero
        for i, v in enumerate(f.coeffs()):
            if v:
                result += basis[i] * v
        return result

    for j in range(11, high + 1):
        r = exact(mon[j - 11])
        t = nmod(j - 1, P)
        assert r[j] == t
        basis.append(-reduce_poly(r - t * mon[j]) / t)

    def vector(r):
        return [int(r[j]) for j in range(11)]

    rows = []
    rhs = []
    for j in range(1, length + 1):
        coefficient = Q * F.derivative() * F ** (j - 1)
        rows.extend(
            map(list, zip(*(vector(reduce_poly(coefficient * mon[i])) for i in range(width))))
        )
        rhs.extend(vector(-val(B) * reduce_poly(F**j) / nmod(j, P)))
    matrix = nmod_mat(rows, P)
    assert matrix.det() == determinant
    sol = matrix.inv() * nmod_mat([[v] for v in rhs], P)
    t = sum(sol[i, 0] * mon[i] for i in range(width))
    assert t.degree() == width - 1
    # Check the original equations without the integration by parts step.
    diff = val(B) - exact(t)
    assert reduce_poly(diff) == val(B)
    for i in range(1, length + 1):
        assert reduce_poly(F**i * diff) == 0
    assert reduce_poly(F ** (length + 1) * diff)[0] == following
    print(n, length, t.degree(), determinant, following)


def product():
    u, r = sp.symbols("u r")
    h = 1 - u**3

    def check(i, b):
        # Differentiate u^(i+1) h^(b+1/2), omitting h^(b-1/2).
        numerator = (i + 1) * u**i * h + (b + sp.Rational(1, 2)) * u ** (i + 1) * h.diff(u)
        alpha = (sp.Integer(i) + 1) / 3
        assert (
            sp.cancel(
                numerator
                - 3 * u**i * ((b + sp.Rational(1, 2) + alpha) * h - (b + sp.Rational(1, 2)))
            )
            == 0
        )
        return sp.cancel((b + sp.Rational(1, 2)) / (b + sp.Rational(1, 2) + alpha))

    assert sp.cancel(check(-3, r) - check(1, -r - 1)) == 0
    assert (
        sp.cancel(
            -2 * u**-3 * h
            + sp.Rational(1, 2) * u**-2 * h.diff(u)
            + 2 * u**-3
            - sp.Rational(1, 2)
        )
        == 0
    )
    print("Two equal ratios and the compact starting class checked")


if __name__ == "__main__":
    product()
    for data in [
        (18, 1, 982, 158),
        (18, 3, 574, 273),
        (18, 6, 430, 356),
        (18, 10, 611, 83),
        (23, 2, 551, 519),
        (34, 3, 889, 371),
        (45, 4, 8, 777),
    ]:
        fit(*data)
