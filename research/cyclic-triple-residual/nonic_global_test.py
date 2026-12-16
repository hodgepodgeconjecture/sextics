"""A fixed-denominator ordinary test for the w-invariant double-cover presentation."""
from itertools import chain

import numpy as np
import sympy as sp

from low_degree_corrections import algebra
from nonic_sparse_corrections import explicit_lift
from octic_source_lift import A, F, axes

BASE = (0, 1, 3, 4, 5)
VARIABLES = tuple(axes[i] for i in BASE)
W = axes[2]
U = sp.Symbol('u')


def base_poly(expr):
    return sp.Poly(expr, *VARIABLES, domain=sp.QQ)


def split_polynomial(expr):
    """Write an invariant polynomial in u=w^3 over the five base variables."""
    data = sp.Poly(expr, W)
    assert all(n % 3 == 0 for (n,), c in data.terms() if c)
    return sp.Poly(sum(c * U**(n//3) for (n,), c in data.terms()), U)


def cover(sextic):
    f = split_polynomial(sextic)
    assert f.degree() == 2 and f.LC() == 1
    return f, base_poly(f.nth(0)), base_poly(f.nth(1))


def remainder(expr, f):
    poly = split_polynomial(expr).rem(f)
    return base_poly(poly.nth(0)), base_poly(poly.nth(1))


def equations(d, e, c, beta, a, b):
    """Return the four left sides before subtracting Ad and Ae."""
    def along(field, p):
        return sum((v * p.diff(x) for x, v in zip(VARIABLES, field)), base_poly(0))
    div_a = sum(v.diff(x) for x, v in zip(VARIABLES, a))
    div_b = sum(v.diff(x) for x, v in zip(VARIABLES, b))
    g = along(b, beta)
    correction = e * div_b - along(b, e)
    return (along(a, c) - c*g, along(a, beta) + along(b, c) - beta*g,
            d*(div_a-g) - along(a, d) - c*correction,
            d*div_b + e*(div_a-g) - along(a, e) - along(b, d) - beta*correction)


def integral_column(polys):
    terms = {(i, m): q for i, poly in enumerate(polys) for m, q in poly.terms() if q}
    scale = sp.ilcm(1, 1, *(q.q for q in terms.values()))
    return {t: int(q*scale) for t, q in terms.items()}


def field_basis(character):
    required = algebra.add_weight(character, algebra.weight(algebra.source)) if character is not None else None
    for block, degree in enumerate((10, 7)):
        for i, j in enumerate(BASE):
            for exp in algebra.monomials(degree, n=5):
                lifted = (*exp[:2], 0, *exp[2:])
                if required is not None and algebra.weight(algebra.sub(lifted, algebra.units[j])) != required:
                    continue
                yield block, i, sp.Poly.from_dict({exp: 1}, VARIABLES, domain=sp.QQ)


def fixed_matrix(d, e, c, beta, character=None):
    """Columns for five components each of degrees ten and seven. None allows mixed weights."""
    columns = []
    zero = base_poly(0)
    for block, i, term in field_basis(character):
        a, b = [zero]*5, [zero]*5
        (a, b)[block][i] = term
        columns.append(integral_column(equations(d, e, c, beta, a, b)))
    rhs = integral_column([base_poly(A)*d, base_poly(A)*e, zero, zero])
    return columns, rhs


def modular_ranks(columns, rhs, prime):
    """Scale in characteristic zero first. Keep the RHS as the final column."""
    all_keys = sorted(set(chain.from_iterable(chain(columns, [rhs]))))
    indices = {key: i for i, key in enumerate(all_keys)}
    matrix = np.zeros((len(indices), len(columns)+1), dtype=np.int64)
    for j, column in enumerate([*columns, rhs]):
        for key, value in column.items():
            matrix[indices[key], j] = value % prime
    pivots = algebra.echelon(matrix, prime=prime)[1]
    return sum(j < len(columns) for j in pivots), len(pivots)


def lifted_residual(sextic, denominator, numerator):
    f, c, beta = cover(sextic)
    d, e = remainder(denominator, f)
    slope = sp.cancel(numerator[2] / W)
    fields = [remainder(sp.expand(numerator[i] - axes[i]*slope), f) for i in BASE]
    a, b = zip(*fields)
    first, second, third, fourth = equations(d, e, c, beta, a, b)
    assert first == base_poly(A)*d and second == base_poly(A)*e
    ordinary = denominator*sum(v.diff(z) for v, z in zip(numerator, axes)) - sum(
        v*denominator.diff(z) for v, z in zip(numerator, axes))
    assert (third, fourth) == remainder(sp.expand(ordinary), f)
    return d, e, c, beta, third.is_zero and fourth.is_zero


if __name__ == '__main__':
    # A genuine positive control with a nonzero w-component before taking the gauge.
    fermat = sum(x**6 for x in axes)
    subset = (0, 1, 2)
    cubic = axes[1]**3
    join = cubic * sum(axes[i]**6 for i in subset)
    field = [cubic*A*z/6 if i in subset else sp.Integer(0) for i, z in enumerate(axes)]
    assert lifted_residual(fermat, join, field)[-1]
    print('Fermat join passes all four global identities.', flush=True)

    den, entries = explicit_lift()
    def expression(poly):
        return sp.Poly.from_dict(poly, axes).as_expr()
    d, e, c, beta, solved = lifted_residual(F, expression(den), [expression(v) for v in entries])
    assert not solved
    columns, rhs = fixed_matrix(d, e, c, beta, (0, 1, 0))
    ranks = modular_ranks(columns, rhs, 101)
    print('Pinned explicit degree-nine denominator, unknowns and ranks:', len(columns), ranks, flush=True)
    assert ranks == (len(columns), len(columns)+1)
