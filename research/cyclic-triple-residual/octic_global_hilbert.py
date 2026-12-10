"""Global Hilbert-function and length bounds for the finite invariant octic section."""
from math import comb

import numpy as np

from octic_dyadic_model import find_split, integral_model, linear_kernel, row_basis, substitute
from octic_quartic_jets import monomials


MAX_DEGREE = 34


def insert_binary(pivots, value):
    """Echelon insertion using the highest set bit as the pivot."""
    while value:
        pivot = value.bit_length() - 1
        if pivot not in pivots:
            pivots[pivot] = value
            return
        value ^= pivots[pivot]


def binary_vector(value, width):
    return [(value >> j) & 1 for j in range(width)]


def split_quotients(quadrics, n, form):
    """Equations after setting form=0 and equations in the colon by form."""
    unit = np.eye(n, dtype=int)[:, np.flatnonzero(form)[0]]
    basis = np.column_stack((unit, linear_kernel(form[None, :])))
    rows = row_basis(substitute(quadrics, basis, 2))
    pairs = monomials(n, 2)
    triples = {t: j for j, t in enumerate(monomials(n, 3))}
    pivots = {}
    supports = [np.flatnonzero(row) for row in rows]
    for k in range(n):
        bits = [1 << triples[tuple(sorted((k, *t)))] for t in pairs]
        for support in supports:
            insert_binary(pivots, sum(bits[j] for j in support))

    # The first len(pairs) cubics, and the first n quadrics, are divisible by x_0.
    width = len(pairs)
    divided = [binary_vector(v, width) for j, v in pivots.items() if j < width]
    divided = np.asarray(divided, dtype=int).reshape(-1, width)
    reordered = row_basis(np.column_stack((rows[:, n:], rows[:, :n])))
    outside = width - n
    linear = reordered[~reordered[:, :outside].any(axis=1), outside:]
    kernel = linear_kernel(linear)
    assert kernel.shape[1] < n
    return row_basis(rows[:, n:]), row_basis(substitute(divided, kernel, 2)), kernel.shape[1]


def hilbert_envelope(equations, n):
    memo = {}

    def visit(rows, dim):
        rows = row_basis(rows)
        key = dim, len(rows), np.packbits(rows).tobytes()
        if key not in memo:
            memo[key] = bound(rows, dim)
        return memo[key]

    def bound(rows, dim):
        if dim == 0:
            return [1] + [0] * MAX_DEGREE
        free = [comb(dim + d - 1, d) for d in range(MAX_DEGREE + 1)]
        free[2] -= len(rows)
        if not len(rows):
            return free
        if free[2] == 0:
            return [1, dim] + [0] * (MAX_DEGREE - 1)
        i, j = np.triu_indices(dim)
        off = dim * (dim - 1) // 2
        reduced = row_basis(rows[:, np.r_[np.flatnonzero(i != j), np.flatnonzero(i == j)]])
        squares = reduced[~reduced[:, :off].any(axis=1), off:]
        if len(squares):
            form = min(squares, key=np.count_nonzero)
        else:
            pair = find_split(rows, dim)
            if pair is None:
                return free
            form = pair[0]
        left, right, remaining = split_quotients(rows, dim, form)
        a, b = visit(left, dim - 1), visit(right, remaining)
        return [a[0], *(a[d] + b[d - 1] for d in range(1, MAX_DEGREE + 1))]

    return visit(equations, n)


def section_basis():
    return np.eye(36, dtype=int)[:, [0, 2, 3, *range(4, 36)]]


def main():
    if not __debug__:
        raise RuntimeError('Run this verifier with Python assertions enabled.')
    model = integral_model()
    section = section_basis()
    infinity = np.eye(36, dtype=int)[:, [0, 2, *range(4, 36)]]
    infinity[3, 0] = 1
    whole = hilbert_envelope(substitute(model, section, 2), 35)
    hyperplane = hilbert_envelope(substitute(model, infinity, 2), 34)
    bound = 0
    saturated = []
    for d in range(MAX_DEGREE + 1):
        bound = min(whole[d], bound + min(comb(34, d), hyperplane[d]))
        saturated.append(bound)
    assert (whole[16], saturated[16], saturated[34]) == (28972142, 28913557, 70176412)
    # The extra quadric on the hyperplane complete intersection kills degrees >=31
    # by duality and the previously certified low-degree syzygies.
    assert saturated[30] == 70169832
    print('Degree-16 homogeneous quotient upper bound', whole[16])
    print('Degree-16 saturated quotient upper bound', saturated[16])
    print('Finite section scheme length upper bound', saturated[30])


if __name__ == '__main__':
    main()
