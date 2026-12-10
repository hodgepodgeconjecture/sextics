"""Exclude invariant octics whose X2^3 coefficient is proportional to the known lift's."""
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from low_degree_corrections import monomial_fields
from nonic_global_test import F, cover, remainder
from octic_equations import accumulate, ordinary_blocks, ordinary_equations
from octic_source_lift import algebra, axes, load_lift


def linear_combination(columns, vector):
    result = {}
    for column, coefficient in zip(columns, vector, strict=True):
        if coefficient:
            accumulate(result, column, int(coefficient))
    return {m: v for m, v in result.items() if v}


def cover_slice():
    denominator, numerator, _ = load_lift()
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    ds, ns, syzygies, multiples = ordinary_blocks(fields, denominator, numerator)
    f, _, _ = cover(F)
    coefficients = [remainder(sp.Poly.from_dict(d, axes).as_expr(), f)[1] for d in ds]
    monomials = sorted(set().union(*(set(e.as_dict()) for e in coefficients)))
    matrix = sp.Matrix([[e.coeff_monomial(m) for e in coefficients] for m in monomials])
    difference = matrix[monomials.index((1, 0, 0, 0, 4)), :] - matrix[monomials.index((0, 1, 1, 0, 3)), :]
    assert list(difference) == [926100] + [0] * 35
    corrections = matrix[:, 1:]
    assert corrections.rank() == 21 and matrix.rank() == 22

    # One column for the original lift, and all corrections fixing its cover coefficient.
    kernel = corrections.nullspace()
    assert len(kernel) == 14
    chart = [sp.eye(36)[:, 0]]
    for v in kernel:
        integral = v * sp.ilcm(*(q.q for q in v))
        chart.append(sp.Matrix.vstack(sp.zeros(1, 1), integral))
    restricted_ds = [linear_combination(ds, v) for v in chart]
    restricted_ns = [[linear_combination([field[j] for field in ns], v) for j in range(6)]
                     for v in chart]
    return restricted_ds, restricted_ns, syzygies, multiples


def verify():
    blocks = cover_slice()
    rows, nuisance_rank = ordinary_equations(blocks)
    assert nuisance_rank == 1374
    n = len(blocks[0])
    pairs = list(combinations_with_replacement(range(n), 2))
    cubics = {m: j for j, m in enumerate(combinations_with_replacement(range(n), 3))}
    assert n == 15 and len(cubics) == 680
    for prime in (101, 103):
        matrix = np.array([[v % prime for v in row] for row in rows], dtype=np.int64)
        reduced, pivots = algebra.echelon(matrix, prime=prime)
        rank = len(pivots)
        assert rank == 77
        products = np.zeros((n * rank, len(cubics)), dtype=np.int64)
        for j in range(n):
            columns = [cubics[tuple(sorted((j,) + pair))] for pair in pairs]
            products[j*rank:(j+1)*rank, columns] = reduced[:rank]
        assert len(algebra.echelon(products, prime=prime)[1]) == len(cubics)
        print(f'Prime {prime}: {rank} independent reduced quadrics, cubic rank {len(cubics)} of {len(cubics)}.')


if __name__ == '__main__':
    verify()
