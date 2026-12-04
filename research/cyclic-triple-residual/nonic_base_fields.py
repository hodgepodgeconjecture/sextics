"""Determine the affine space of possible second numerator fields for the whole base family."""
from itertools import combinations

import numpy as np
import sympy as sp

from nonic_base_denominators import base_family, field_matrices
from nonic_classes import sparse_integer_rank
from nonic_global_test import BASE, F, VARIABLES, base_poly, cover, field_basis, integral_column, remainder
from nonic_ordinary import block
from nonic_sparse_corrections import CHARACTER, algebra, axes, explicit_lift, monomial_fields


def expression(poly):
    return sp.Poly.from_dict(poly, axes).as_expr()


def second_field(numerator, sextic):
    slope = sp.cancel(expression(numerator[2])/axes[2])
    return [remainder(expression(numerator[i]) - axes[i]*slope, sextic)[1] for i in BASE]


def field_family(chart):
    sextic, c, beta = cover(F)
    a_columns = [integral_column((m*c.diff(VARIABLES[i]), m*beta.diff(VARIABLES[i])))
                 for k, i, m in field_basis(CHARACTER) if k == 0]
    assert len(a_columns) == 827 and sparse_integer_rank(a_columns) == 770
    _, distinguished = explicit_lift()
    fields = monomial_fields(4, CHARACTER, remove_euler=True)
    lifts = [distinguished] + [[{algebra.add(algebra.source, m): 7} if j == i else {} for j in range(6)]
                               for i, m in fields]
    coordinates = [(i, m.monoms()[0]) for k, i, m in field_basis(CHARACTER) if k == 1]
    def row(field):
        parts = [component.as_dict() for component in second_field(field, sextic)]
        return [parts[i].get(m, 0) for i, m in coordinates]
    bases = chart.T*sp.Matrix([row(field) for field in lifts])
    _, _, koszul, _ = block(CHARACTER, algebra.polynomial)
    echelon, pivots = sp.Matrix([row(field) for field in koszul]).rref()
    assert len(pivots) == 174
    directions = echelon[:len(pivots), :]
    reduced = bases - bases[:, list(pivots)]*directions
    assert reduced[1:, :].is_zero_matrix
    origin = reduced[0, :]
    assert {coordinates[j]: v for j, v in enumerate(origin) if v} == {
        (3, (2, 1, 3, 0, 1)): 1470,
        (4, (1, 0, 3, 2, 1)): -12348,
        (4, (3, 0, 3, 1, 0)): -sp.Rational(111307, 3),
    }
    return sp.Matrix.vstack(origin, directions), coordinates


def reduce_matrix(matrix):
    return np.array(matrix.applyfunc(lambda x: int(x.p)*pow(int(x.q), -1, 101) % 101).tolist(), dtype=np.int64)


def component_tests(family, coordinates):
    possible = {}
    for size in (1, 2):
        for mask in combinations(range(5), size):
            forbidden = [j for j, (i, m) in enumerate(coordinates) if i not in mask]
            kernel = family[:, forbidden].T.nullspace()
            if any(vector[0] for vector in kernel):
                possible[mask] = len(kernel)-1
    assert possible == {(0, 1): 30, (1, 3): 27, (3, 4): 31}
    print('Two-component choices meeting the affine field space and their dimensions:', possible)


if __name__ == '__main__':
    chart, denominators = base_family()
    family, coordinates = field_family(chart)
    component_tests(family, coordinates)
    fields = reduce_matrix(family)
    assert len(algebra.echelon(fields)[1]) == 175
    matrices = field_matrices(denominators)
    assert len(algebra.echelon((matrices @ fields[0]).T)[1]) == 28
    # Rank of a bilinear tensor on all 28 denominator coordinates and 23 field coordinates.
    rng = np.random.default_rng(1)
    for width in (20, 21, 22, 23):
        directions = rng.integers(-2, 3, (width-1, 174)) @ fields[1:] % 101
        restricted = np.vstack([fields[0], directions])
        products = (matrices @ restricted.T).transpose(1, 0, 2).reshape(645, -1) % 101
        assert len(algebra.echelon(products)[1]) == 28*width
    print('All denominator coordinates versus the selected 23-dimensional field space: rank 644 of 644.')
