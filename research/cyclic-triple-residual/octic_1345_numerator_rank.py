"""Bound the homogeneous common-numerator kernel on t*x23 != 0."""
from math import lcm

import sympy as sp

from octic_equations import accumulate, cross, load_lift, monomial_fields, ordinary_blocks, residual_rows
from octic_shear_pole_tests import independent_columns


def anchor_pencil(blocks, multiples):
    """Retain only coefficients of t and x23 after eliminating the other products."""
    eliminate = list(multiples)
    for i, block in enumerate(blocks):
        if i not in (0, 23):
            eliminate.extend(block)
    rows, _ = residual_rows(eliminate + blocks[0] + blocks[23], len(eliminate))
    matrix, pivots = sp.Matrix(rows).rref()
    k = len(blocks[0])
    return matrix[:len(pivots), :k], matrix[:len(pivots), k:]


def separate_forms(left, right):
    """Rows on k that vanish individually when both anchors are units."""
    rows = sp.zeros(0, left.cols)
    for first, second in ((left, right), (right, left)):
        kernel = first.T.nullspace()
        if kernel:
            rows = rows.col_join(sp.Matrix.hstack(*kernel).T * second)
    matrix, pivots = rows.rref()
    return matrix[:len(pivots), :], pivots


def restrict_kernel(blocks, matrix, pivots):
    """Use a rational basis of the constant kernel and clear each column denominator."""
    free = [j for j in range(matrix.cols) if j not in pivots]
    result = [[] for _ in blocks]
    for j in free:
        scalars = list(matrix[:, j])
        common = lcm(*(int(v.q) for v in scalars))
        for block, out in zip(blocks, result, strict=True):
            column = {m: common*v for m, v in block[j].items()}
            for p, scale in zip(pivots, scalars, strict=True):
                if scale:
                    accumulate(column, block[p], -int(common*scale))
            out.append({m: v for m, v in column.items() if v})
    return result


def verify():
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in (1, 3, 4, 5)]
    denominator, numerator, _ = load_lift()
    ds, _, _, _ = ordinary_blocks(fields, denominator, numerator)
    independent, multiples = independent_columns()
    assert len(independent) == 129 and len(ds) == 31
    blocks = [[cross(d, s) for s in independent] for d in ds]
    for expected in (8, 2, 3, 4, 1, 0):
        left, right = anchor_pencil(blocks, multiples)
        matrix, pivots = separate_forms(left, right)
        assert len(pivots) == expected
        if not pivots:
            break
        blocks = restrict_kernel(blocks, matrix, pivots)
    # These columns give minor c*t^4, independent of all other parameters.
    pure = [j for j in range(left.cols) if not any(right[:, j])]
    _, selected = left[:, pure].rref()
    columns = [pure[p] for p in selected]
    assert left.rows == len(columns) == 4 and left[:, columns].det() != 0
    assert left.cols == 111
    print('After 18 constant forms, a rank-four pencil leaves at most 107 homogeneous numerator directions.')


if __name__ == '__main__':
    verify()
