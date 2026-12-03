"""An explicit new (0,1,0) class and projective tests of its sparse corrections."""
from collections import Counter
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp

from low_degree_corrections import algebra, monomial_fields, quotient_columns
from octic_equations import accumulate, coefficients, cross
from octic_source_lift import A, F, axes

CHARACTER = (0, 1, 0)


def explicit_lift():
    X, x, w, y, a, b = axes
    linear = 5*x*y*a + 14*w**3
    components = [
        -126*X*a**2*linear,
        126*(5*X*w**3*a*b + 14*w**6 - 42*y**6),
        -w*(25*X*x**2*y*b + 1764*x**5 + 210*w**3*y*a),
        126*y*(5*X*a**3*b + 42*x**5 + 5*w**3*y*a),
        15*X*x*b*linear,
        0,
    ]
    numerator = [7*X*y**3*c for c in components]
    derivative = sum(n * F.diff(z) for n, z in zip(numerator, axes))
    denominator = sp.cancel(derivative / A)
    assert sp.expand(derivative - A*denominator) == 0
    denominator = coefficients(denominator)
    assert len(denominator) == 25 and all(sum(m) == 9 and algebra.weight(m) == CHARACTER for m in denominator)
    assert quotient_columns([denominator], 9, CHARACTER).any()
    return denominator, [coefficients(v) for v in numerator]


def quadratic_columns():
    denominator, numerator = explicit_lift()
    fields = monomial_fields(4, CHARACTER, remove_euler=True)
    fields_in_chart = len(fields) + 1
    columns = {(0, 0): cross(denominator, numerator)}
    for i, (a, m) in enumerate(fields, 1):
        d = algebra.shifted(algebra.gradient[a], m)
        n = [{} for _ in axes]
        n[a] = {algebra.add(algebra.source, m): 7}
        mixed = cross(d, numerator)
        accumulate(mixed, cross(denominator, n))
        columns[0, i] = mixed
        for j, (b, t) in enumerate(fields[:i], 1):
            shift = algebra.add(algebra.source, algebra.add(m, t))
            hessian = algebra.derivative(algebra.gradient[a], b)
            columns[j, i] = algebra.shifted(hessian, shift, -7*(1 + (i != j)))
    pairs = list(combinations_with_replacement(range(fields_in_chart), 2))
    target = algebra.add_weight(algebra.add_weight(CHARACTER, CHARACTER), algebra.weight(algebra.source))
    matrix = quotient_columns([columns[p] for p in pairs], 18, target)
    return matrix, {p: i for i, p in enumerate(pairs)}, len(fields)


def span_full_degree(quadrics, n, degree):
    pairs = list(combinations_with_replacement(range(n), 2))
    terms = list(combinations_with_replacement(range(n), degree))
    position = {m: i for i, m in enumerate(terms)}
    multipliers = list(combinations_with_replacement(range(n), degree - 2))
    products = np.zeros((len(multipliers) * len(quadrics), len(terms)), dtype=np.int64)
    for i, m in enumerate(multipliers):
        shift = [position[tuple(sorted(m + q))] for q in pairs]
        products[i*len(quadrics):(i+1)*len(quadrics), shift] = quadrics
    return len(algebra.echelon(products)[1]) == len(terms)


def vanishing_degree(matrix, lookup, support):
    variables = (0, *support)
    columns = [lookup[p] for p in combinations_with_replacement(variables, 2)]
    reduced, pivots = algebra.echelon(matrix[:, columns])
    if len(pivots) == len(columns):
        return 2
    for degree in (3, 4):
        if span_full_degree(reduced[:len(pivots)], len(variables), degree):
            return degree
    raise AssertionError(f'Unresolved projective support {support}')


if __name__ == '__main__':
    matrix, lookup, n = quadratic_columns()
    assert n == 59
    counts = Counter(vanishing_degree(matrix, lookup, support)
                     for support in combinations(range(1, n+1), 3))
    assert counts == {2: 31836, 3: 672, 4: 1}
    five = tuple(sorted(i+1 for i in (50, 37, 30, 15, 18)))
    assert vanishing_degree(matrix, lookup, five) == 2
    print('All', sum(counts.values()), 'coordinate triples excluded, by degree:', dict(sorted(counts.items())))
    print('The specified five-field slice spans every quadric on its projective 5-plane.')
