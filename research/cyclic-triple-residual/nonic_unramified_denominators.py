"""Verify the dyadic obstruction over every finite unramified extension of Q_2."""
import numpy as np

from nonic_common_field import coefficient_system
from nonic_dyadic_denominators import binary_echelon, integral_lattice, primitive_basis, transform_quadrics
from nonic_varying_cubic_obstruction import rational_quadrics


# Each triple witnesses an exactly checked quadratic relation L*M=0 in the
# current coordinates. Bits encode, respectively, equation rows and the two
# linear forms. Children take L=0 and M=0 in that order.
SPLITS = [
    (262144, 4096, 1862), (262144, 4096, 1542), (75264, 258, 1862),
    (4096, 64, 326), (128, 82, 210), (32, 32, 43), (16, 16, 85),
    (8, 8, 7), (8, 8, 29), (16, 16, 13), (131072, 2048, 260),
    (12288, 160, 898), (2048, 32, 166), (4096, 128, 98), (8, 8, 17),
    (2048, 16, 402), (2048, 32, 226), (4096, 64, 326), (4096, 256, 210),
    (8192, 256, 36), (64, 42, 106), (32, 32, 43), (32, 32, 5), (64, 64, 309),
]


def linear_kernel(laws, n):
    rows, pivots = binary_echelon(laws)
    free = [i for i in range(n) if i not in pivots]
    matrix = np.zeros((n, len(free)), dtype=np.uint8)
    matrix[free] = np.eye(len(free), dtype=np.uint8)
    matrix[pivots] = rows[:, free]
    return matrix


def restrict_mod_two(quadrics, change):
    n, k = change.shape
    a, b = np.triu_indices(n)
    upper = np.zeros((len(quadrics), n, n), dtype=np.uint8)
    upper[:, a, b] = quadrics
    values = change.T @ upper @ change % 2
    i, j = np.triu_indices(k)
    return np.where(i == j, values[:, i, j], values[:, i, j] ^ values[:, j, i])


def square_restrictions(quadrics, n):
    change = np.eye(n, dtype=np.uint8)
    while n:
        i, j = np.triu_indices(n)
        mixed = np.flatnonzero(i != j)
        order = np.r_[mixed, np.flatnonzero(i == j)]
        rows, pivots = binary_echelon(quadrics[:, order])
        count = sum(p < len(mixed) for p in pivots)
        laws = rows[count:, len(mixed):]
        if not len(laws):
            break
        # A sum of squares in characteristic two is the square of a linear
        # form. Its vanishing implies the linear restriction over every field.
        kernel = linear_kernel(laws, n)
        change = change @ kernel % 2
        quadrics = restrict_mod_two(quadrics, kernel)
        n = kernel.shape[1]
    return binary_echelon(quadrics)[0], change


def bits(mask, n):
    assert 0 < mask < 1 << n
    return np.array([(mask >> i) & 1 for i in range(n)], dtype=np.uint8)


def check_splits(quadrics, original, splits):
    rows, space = square_restrictions(quadrics, original.shape[1])
    original = original @ space % 2
    if not original.any():
        return 1
    n = space.shape[1]
    index, left, right = next(splits)
    L, M = bits(left, n), bits(right, n)
    i, j = np.triu_indices(n)
    product = (L[i]*M[j]) ^ ((i != j)*L[j]*M[i])
    assert np.array_equal(bits(index, len(rows)) @ rows % 2, product)
    leaves = 0
    for factor in (L, M):
        kernel = linear_kernel(factor[None, :], n)
        leaves += check_splits(restrict_mod_two(rows, kernel), original @ kernel % 2, splits)
    return leaves


def unramified_test(rows):
    n = 28
    original = np.eye(n, dtype=np.uint8)
    for step, expected in enumerate((11, 15, 24)):
        basis = primitive_basis(rows)
        reduction = np.array([[v % 2 for v in row] for row in basis], dtype=np.uint8)
        quadrics, space = square_restrictions(reduction, n)
        assert space.shape[1] == expected
        if step == 0:
            assert len(quadrics) == 1 and not space[0].any()
        if step == 2:
            certificate = iter(SPLITS)
            leaves = check_splits(quadrics, original @ space % 2, certificate)
            assert leaves == 25 and next(certificate, None) is None
            print('All 25 algebraic residue branches force zero in original coordinates.', flush=True)
            return
        span, pivots = binary_echelon(space.T)
        change = integral_lattice(span.T, pivots)
        rows = transform_quadrics(basis, change)
        original = original @ (change % 2).astype(np.uint8) % 2


if __name__ == '__main__':
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    assert n == 28
    unramified_test(rational_quadrics(third+fourth, n, (6468, 1813, 28)))
