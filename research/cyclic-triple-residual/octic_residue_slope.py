"""Eliminate the nonzero finite slopes in the second octic endpoint fiber."""
import numpy as np

from octic_dyadic_model import geometric_cover, linear_kernel, row_basis, substitute
from octic_quartic_jets import monomials


def product(a, b):
    """Multiply binary polynomials stored least-significant coefficient first."""
    result = 0
    while b:
        bit = b & -b
        result ^= a << (bit.bit_length() - 1)
        b ^= bit
    return result


def kernel_bound(rows):
    """Solve monomial pivots over F_2[r,r^-1]. Any unused rows give further constraints."""
    free = set(range(len(rows[0])))
    pivots = []
    for i in range(len(rows)):
        choices = [(v.bit_length(), sum(bool(x) for x in row), j, k)
                   for j, row in enumerate(rows[i:], i)
                   for k in free if (v := row[k]) and not v & (v - 1)]
        if not choices:
            break
        _, _, j, k = min(choices)
        rows[i], rows[j] = rows[j], rows[i]
        pivot_row = rows[i]
        for j, other in enumerate(rows):
            if j == i or not other[k]:
                continue
            reduced = [product(x, pivot_row[k]) ^ product(y, other[k])
                       for x, y in zip(other, pivot_row)]
            power = min(((x & -x).bit_length() - 1 for x in reduced if x), default=0)
            rows[j] = [x >> power for x in reduced]
        free.remove(k)
        pivots.append(k)
    free = sorted(free)
    power = max(rows[i][j].bit_length() - 1 for i, j in enumerate(pivots))
    kernel = [[0] * len(free) for _ in rows[0]]
    for i, j in enumerate(pivots):
        coefficient = rows[i][j]
        assert coefficient and not coefficient & (coefficient - 1)
        assert all(rows[i][k] == 0 for k in pivots if k != j)
        kernel[j] = [rows[i][k] << (power + 1 - coefficient.bit_length()) for k in free]
    for i, j in enumerate(free):
        kernel[j][i] = 1 << power
    assert free
    return kernel


def check_nonzero_slopes(mixed, quadratic):
    # Dehomogenize the center to (1,r). The unknowns are the scale and 31 transverse normals.
    coefficients = (mixed.reshape(-1, 4, 31) * (1 << np.arange(4))[None, :, None]).sum(axis=1)
    kernel = kernel_bound(coefficients.tolist())
    pairs = monomials(len(kernel[0]), 2)
    system = np.zeros((len(quadratic), 1 + len(pairs)), dtype=np.int64)
    system[:, 0] = (quadratic[:, :5] * (1 << np.arange(5))).sum(axis=1)
    for col, (i, j) in enumerate(monomials(31, 2)):
        if not any(kernel[i]) or not any(kernel[j]):
            continue
        values = np.array([product(kernel[i][a], kernel[j][b]) ^
                           (product(kernel[i][b], kernel[j][a]) if a != b else 0)
                           for a, b in pairs], dtype=np.int64)
        for power in range(3):
            index = 5 + power * 496 + col
            system[:, 1:] ^= quadratic[:, index:index + 1] * (values << power)
    # Find a monomial multiple of every individual square in the equation module.
    shifts = 4
    width = int(system.max()).bit_length() + shifts
    pivots = {}

    def reduce(value, insert):
        while value:
            k = value.bit_length() - 1
            if k not in pivots:
                if insert:
                    pivots[k] = value
                break
            value ^= pivots[k]
        return value

    for row in np.unique(system, axis=0):
        encoded = sum(int(v) << (j * width) for j, v in enumerate(row))
        for t in range(shifts + 1):
            reduce(encoded << t, True)
    for col in [0, *[j + 1 for j, (a, b) in enumerate(pairs) if a == b]]:
        assert any(reduce(1 << (col * width + t), False) == 0 for t in range(width))


def check_slope_line(jets):
    assert not jets[:, 5:10].any()
    mixed = jets[:, 10:134]
    # Cancel all four coefficients of each mixed cubic, before evaluating at any slope.
    left = linear_kernel(mixed.T).T
    quadratic = row_basis(left @ np.column_stack((jets[:, :5], jets[:, 134:])) % 2)
    mixed = row_basis(mixed)
    check_nonzero_slopes(mixed, quadratic)
    for end in (0, 1):
        kernel = linear_kernel(mixed[:, (3 * end) * 31:(3 * end + 1) * 31])
        start = 5 + 2 * end * 496
        restriction = substitute(quadratic[:, start:start + 496], kernel, 2)
        count, k = len(quadratic), kernel.shape[1]
        system = np.column_stack((quadratic[:, 4 * end], np.zeros((count, k), dtype=int), restriction))
        leaves = geometric_cover(row_basis(system), k + 1)
        assert len(leaves) == 1
        point, residual = leaves[0]
        assert point.shape == (k + 1, 1) and point[0, 0] == 1
        assert not point[1:].any() and not len(residual)
