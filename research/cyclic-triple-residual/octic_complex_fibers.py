"""Exclude geometric octic fibers on seven dyadic center residue classes."""
from itertools import product

import numpy as np

from octic_dyadic_model import (
    binary_echelon, geometric_cover, integral_model, linear_kernel,
    solve_linear, special_plane, substitute,
)


def carry(digits, e):
    # Coefficient ring Z_2[pi], pi^e=2. The digit in place j carries to j+e.
    digits = digits.copy()
    for j in range(len(digits)):
        if j + e < len(digits):
            digits[j + e] += digits[j] // 2
        digits[j] %= 2
    return digits


def change_variables(digits, basis, e):
    # A multiple of 2^24 in a single digit is invisible at the retained precision.
    return carry(np.stack([substitute(forms, basis, 1 << 24) for forms in digits]), e)


def fiber_equations(forms, center):
    basis = np.zeros((36, 33), dtype=np.int64)
    basis[:4, 0] = center
    basis[4:, 1:] = np.eye(32, dtype=np.int64)
    return substitute(forms, basis, 256)


def exclude_fiber(forms, center):
    n = 32
    affine = fiber_equations(forms, center)
    # Two input digits remain sufficient after every weighted step:
    # the first omitted digit has new order at least 2*precision - 2.
    precision = 2
    digits = np.stack([(affine >> j) % 2 for j in range(precision)])
    e = 1
    i, j = np.triu_indices(n + 1)
    nullities = []
    for _ in range(3):
        assert not digits[0, :, 0].any()
        constant = digits[1, :, 0]
        jacobian = digits[0, :, 1:n + 1]
        kernel = linear_kernel(jacobian)
        k = kernel.shape[1]
        nullities.append(k)
        quadratic = substitute(digits[0, :, n + 1:], kernel, 2)
        leading = np.column_stack((constant, np.zeros((len(digits[0]), k), dtype=np.int64), quadratic))
        rows, pivots = binary_echelon(np.column_stack((jacobian, leading)))
        r = sum(t < n for t in pivots)
        leading = rows[r:len(pivots), n:]
        survivors = geometric_cover(leading, k + 1)
        if not survivors:
            return nullities
        assert len(survivors) == 1
        point, remaining = survivors[0]
        assert point.shape == (k + 1, 1) and point[0, 0] == 1 and not len(remaining)
        free_value = point[1:, 0]

        # Split free and pivot variables. Over rho^2=pi, scale the former by
        # rho and the latter by pi; all terms become divisible by pi.
        pivot_columns = [t for t in pivots if t < n]
        split = np.eye(n + 1, dtype=np.int64)
        split[1:, 1:] = np.column_stack((kernel, np.eye(n, dtype=np.int64)[:, pivot_columns]))
        old = change_variables(digits, split, e)
        weights = np.r_[0, np.ones(k, dtype=np.int64), np.full(r, 2, dtype=np.int64)]
        offsets = weights[i] + weights[j] - 2
        digits = np.zeros_like(old)
        for index in range(precision):
            for offset in np.unique(offsets):
                dest = 2 * index + offset
                columns = offsets == offset
                if dest < 0:
                    assert not old[index, :, columns].any()
                elif dest < precision:
                    digits[dest, :, columns] = old[index, :, columns]
        # Previously omitted digits have new exponents at least 2*precision-2.
        e *= 2
        point = np.r_[1, free_value, np.zeros(r, dtype=np.int64)]
        constant_at_point = digits[0] @ (point[i] * point[j])
        pivot_linear = digits[0, :, 1 + k:n + 1]
        value, ambiguity = solve_linear(pivot_linear, constant_at_point)
        assert ambiguity.shape[1] == 0
        point[1 + k:] = value
        translate = np.eye(n + 1, dtype=np.int64)
        translate[:, 0] = point
        digits = change_variables(digits, translate, e)
    raise AssertionError('The third leading system must be empty.')


if __name__ == '__main__':
    model = integral_model()
    special_plane(model)
    for mask in (4, 5, 9, 10, 11, 12, 13):
        center = np.array([(mask >> i) & 1 for i in range(4)], dtype=np.int64)
        pivot = np.flatnonzero(center)[0]
        others = [i for i in range(4) if i != pivot]
        histories = []
        for bits in product((0, 2), repeat=3):
            representative = center.copy()
            representative[others] += bits
            histories.append(exclude_fiber(model, representative))
        assert len(histories) == 8
        print('Center mask', mask, 'all eight projective lifts modulo 4 excluded; sample nullities', histories[0])
