"""Project the global invariant octic equations to tangential differences and the X0 transverse coefficient."""
from math import comb

import numpy as np

from octic_1345_difference_fibers import graded_dimensions
from octic_dyadic_model import integral_basis, substitute
from octic_equations import algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_equations


def projection(fields):
    quadratics = [m for m in algebra.monomials(2) if algebra.weight(m) == (0, 0, 0)]
    groups = [[0]]
    coordinates = np.zeros((9, len(fields)+1), dtype=np.int64)
    transverse_x0 = [j for j, (i, m) in enumerate(fields, 1) if i == 0 and not m[0]]
    assert len(transverse_x0) == 1 and fields[transverse_x0[0]-1][1] == (0, 1, 0, 0, 0, 2)
    coordinates[8, transverse_x0[0]] = 1
    for j, m in enumerate(quadratics):
        # The standard Euler representative has H_Y2=0. The shared X
        # multiplier, its X2 departure and the Y0 multiplier are arbitrary.
        indices = [1 + fields.index((i, algebra.add(m, algebra.units[i]))) for i in range(5)]
        groups.extend([indices[:3], [indices[2]], [indices[3]]])
        coordinates[j, indices[0]] = -1
        coordinates[j, indices[1]] = 1
        coordinates[4+j, indices[4]] = 1
    groups.extend([j] for j, (i, m) in enumerate(fields, 1) if i != 0 and m[i] == 0)
    basis = np.zeros((1+len(fields), len(groups)), dtype=np.int64)
    for j, group in enumerate(groups):
        basis[group, j] = 1
    assert basis.shape == (36, 27)
    assert not np.any(coordinates @ basis)
    assert len(algebra.echelon(basis, prime=101)[1]) == 27
    assert len(algebra.echelon(coordinates, prime=101)[1]) == 9
    return basis


if __name__ == '__main__':
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    rows, nuisance_rank = ordinary_equations(ordinary_blocks(fields, *load_lift()[:2]))
    assert nuisance_rank == 1420
    rows = integral_basis(rows, 100, 1, prime=101)
    assert len(rows) == 62
    basis = projection(fields)
    restricted = substitute(rows, basis, 101)
    rank = len(algebra.echelon(restricted, prime=101)[1])
    n = basis.shape[1]
    dims = [1, n, comb(n+1, 2)-rank] + graded_dimensions(restricted, n, 6)
    assert dims == [1, 27, 316, 1980, 5860, 0]
    print('Global section', dims, 'generator bound', sum(dims), flush=True)
