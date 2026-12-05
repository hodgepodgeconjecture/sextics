"""Direct common-numerator ranks and characteristic-zero dimension bounds in the eight cases."""
import argparse
from fractions import Fraction
from math import lcm

import numpy as np

from nonic_base_denominators import algebra
from nonic_common_field import coefficient_system
from nonic_dyadic_denominators import primitive_basis, transform_quadrics
from nonic_field_elimination import substitute
from nonic_global_base_quadrics import check_factored_rows
from nonic_unramified_denominators import square_restrictions
from nonic_varying_cubic_obstruction import rational_quadrics


FACTORS = (
    (29, {0: -1556473, 15: 2, 26: 2}),
    (37, {5: -3, 11: 1}),
    (240, {0: -7875, 8: 1, 14: 1, 19: -1}),
)


def branch_chart(mask):
    embedding = [{i: 1} for i in range(259)]
    for bit, (field, form) in enumerate(FACTORS):
        if mask & (1 << bit):
            pivot = max(form)
            embedding[pivot] = {i: Fraction(-c, form[pivot]) for i, c in form.items() if i != pivot}
        else:
            embedding[field] = {}
    free = sorted(set().union(*(set(r) for r in embedding)))
    positions = {v: i for i, v in enumerate(free)}
    scales = {v: lcm(*(r[v].denominator for r in embedding if v in r)) for v in free}
    embedding = [{positions[v]: int(c*scales[v]) for v, c in r.items()} for r in embedding]
    n = sum(v < 28 for v in free)
    denominator = np.array([[r.get(i, 0) for i in range(n)] for r in embedding[:28]], dtype=np.int64)
    assert denominator.shape == (28, 28-mask.bit_count())
    for bit, (field, form) in enumerate(FACTORS):
        if mask & (1 << bit):
            assert not np.any(sum(c*denominator[i] for i, c in form.items()))
        else:
            assert not embedding[field]
    return embedding, denominator, len(free)


def direct_rank(equations, denominator, width, mask):
    n = denominator.shape[1]
    values = np.random.default_rng(7919).integers(1, 101, n)
    values[0] = 1
    original = denominator @ values
    for i, (_, form) in enumerate(FACTORS):
        zeros = sum(c*original[j] for j, c in form.items()) == 0
        assert zeros == bool(mask & (1 << i))
    matrix = np.zeros((len(equations), width-n+1), dtype=np.int64)
    for r, eq in enumerate(equations):
        for (i, j), c in eq.items():
            if j < n:
                matrix[r, -1] += (c % 101)*values[i]*values[j]
            else:
                matrix[r, j-n] += (c % 101)*values[i]
    _, pivots = algebra.echelon(matrix % 101)
    assert len(pivots) == matrix.shape[1]
    return len(pivots)-1


def test_strata(equations, quadrics, reproject=False):
    check_factored_rows(equations)
    for mask in range(8):
        embedding, denominator, width = branch_chart(mask)
        n = denominator.shape[1]
        restricted = substitute(equations, embedding)
        rank = direct_rank(restricted, denominator, width, mask)
        restricted_quadrics = transform_quadrics(quadrics, denominator)
        if reproject:
            # Restrictions of global denominator consequences belong to the
            # case's mixed-product elimination. Equal ranks prove equality over Q.
            expected = (n*(width-n), 1808 if mask & 4 else 1810, 28)
            local = rational_quadrics(restricted, n, expected)
            for forms in (local, restricted_quadrics):
                matrix = np.array([[v % 101 for v in row] for row in forms], dtype=np.int64)
                assert len(algebra.echelon(matrix)[1]) == 28
        basis = primitive_basis(restricted_quadrics)
        reduction = np.array([[v % 2 for v in row] for row in basis], dtype=np.uint8)
        remaining, span = square_restrictions(reduction, n)
        assert len(remaining) <= 1
        bound = span.shape[1]-1-len(remaining)
        assert rank == 228+mask.bit_count() and bound == 9-mask.bit_count()
        print(f'Case {mask}: ranks {rank} and {rank+1}, complex dimension at most {bound}.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reproject', action='store_true', help='repeat exact mixed-product elimination in all eight cases')
    options = parser.parse_args()
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    equations = third+fourth
    test_strata(equations, rational_quadrics(equations, n, (6468, 1813, 28)), options.reproject)
