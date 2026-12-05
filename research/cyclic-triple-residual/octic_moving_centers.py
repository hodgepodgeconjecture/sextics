"""Exclude octic section centers of absolute ramification index at most two."""
import numpy as np

from octic_dyadic_model import geometric_cover, integral_model, linear_kernel, row_basis, special_plane, substitute
from octic_endpoint_fibers import initial_line
from octic_moving_weights import exclude_weights
from octic_quartic_jets import cone_at_point, divided_layers, monomials, quadratic_and_cubic, quartic_jets, rescale, shear
from octic_residue_slope import check_nonzero_slopes

N = 35
PARAMETERS = (33, 34)
PAIRS = monomials(N, 2)


def family(model, endpoint, powers):
    """Keep the center displacements as two independent homogeneous variables."""
    if not __debug__:
        raise RuntimeError('The octic verifiers require Python assertions to be enabled.')
    inclusion = np.zeros((36, N), dtype=int)
    inclusion[endpoint, 0] = 1
    inclusion[4:, 1:33] = np.eye(32, dtype=int)
    for j, i in zip(PARAMETERS, (i for i in (0, 2, 3) if i != endpoint)):
        inclusion[i, j] = 1
    raw = substitute(model, inclusion, 256)
    fixed = np.eye(N, dtype=int)[:, :33]
    initial_line(substitute(raw, fixed, 256), endpoint)
    w = np.ones(N, dtype=int)
    w[0], w[33:] = 0, powers
    weights = np.array([w[i] + w[j] for i, j in PAIRS])
    digits = np.zeros((12, *raw.shape), dtype=np.uint8)
    for j in range(8):
        positions = 2 * j + weights - 1
        assert not ((raw[:, positions < 0] >> j) % 2).any()
        cols = np.flatnonzero((positions >= 0) & (positions < len(digits)))
        digits[positions[cols], :, cols] = ((raw[:, cols] >> j) % 2).T
    scaled, _ = divided_layers(digits, 2, 8)
    space = np.zeros((N, 4), dtype=int)
    space[0, 0] = space[33, 2] = space[34, 3] = 1
    if endpoint == 0:
        space[24, 0] = space[12, 1] = space[31, 1] = 1
    else:
        space[28, 1] = 1
    leaves = geometric_cover(scaled[0], N, nonzero=(0,))
    assert len(leaves) == 1 and not len(leaves[0][1])
    assert np.array_equal(row_basis(leaves[0][0].T), row_basis(space.T))
    return raw, scaled


def cancel(block, keep):
    """Row-reduce over F_2, canceling every column of block before retaining coefficients."""
    width = keep.shape[1]
    pivots = {}
    residual = {}
    for packed in np.packbits(np.column_stack((keep, block)), axis=1, bitorder='little'):
        value = int.from_bytes(packed.tobytes(), 'little')
        while value:
            pivot = value.bit_length() - 1
            table = pivots if pivot >= width else residual
            if pivot not in table:
                table[pivot] = value
                break
            value ^= table[pivot]
    return np.array([[(v >> i) & 1 for i in range(width)] for v in residual.values()],
                    dtype=int).reshape(-1, width)


def split_parameters(matrix, p, degree, width):
    terms = monomials(p, degree)
    fixed = np.array([all(j < p - 2 for j in t) for t in terms])
    grouped = matrix.reshape(len(matrix), len(terms), width)
    return tuple(grouped[:, mask].reshape(len(matrix), -1) for mask in (fixed, ~fixed))


def independent_conditions(jets, p):
    """Cancel the two parameter variables identically, before evaluating any residue."""
    n = N - p
    pure = len(monomials(p, 4))
    mixed = len(monomials(p, 3)) * n
    constant = jets[:, :pure]
    reduction = jets[:, pure:]
    if reduction[:, :pure].any():
        rows = cancel(reduction[:, :pure], np.column_stack((constant, reduction[:, pure:])))
        constant, higher = rows[:, :pure], rows[:, pure:]
    else:
        higher = reduction[:, pure:]
    jacobian, quadratic = higher[:, :mixed], higher[:, mixed:]
    j0, j1 = split_parameters(jacobian, p, 3, n)
    c0, c1 = split_parameters(constant, p, 4, 1)
    t0, t1 = split_parameters(quadratic, p, 2, n * (n + 1) // 2)
    linear = row_basis(cancel(j1, j0))
    second = row_basis(cancel(np.column_stack((jacobian, c1, t1)), np.column_stack((c0, t0))))
    return linear, second


def cone(linear, constant, quadratic):
    kernel = linear_kernel(linear)
    k = kernel.shape[1]
    eq = np.column_stack((constant, np.zeros((len(constant), k), dtype=int), substitute(quadratic, kernel, 2)))
    cones = []
    for space, residual in geometric_cover(row_basis(eq), k + 1):
        assert not len(residual)
        cones.append(row_basis(np.vstack((space[0], kernel @ space[1:] % 2)).T))
    return cones


def expect(cones, n, supports):
    """Check the entire projective linear space, including the leading scale in position zero."""
    if not supports:
        assert not cones
        return
    matrix = np.zeros((len(supports), n + 1), dtype=int)
    for i, support in enumerate(supports):
        matrix[i, support] = 1
    assert len(cones) == 1 and np.array_equal(cones[0], row_basis(matrix))


def point_test(sources, e, center, expected, translate=()):
    local = [(shear(f, t, center, translate, e), t) for f, t in sources]
    linear, second = independent_conditions(quartic_jets(local, N, (center, *PARAMETERS), e), 3)
    remaining = [j for j in range(33) if j != center]
    supports = [[0 if j is None else 1 + remaining.index(j) for j in support] for support in expected]
    expect(cone(linear, second[:, 0], second[:, 1:]), len(remaining), supports)


def line_test(sources, mixed):
    linear, second = independent_conditions(quartic_jets(sources, N, (0, 28, *PARAMETERS), 2), 4)
    check_nonzero_slopes(linear, second)
    for end in ((0, 1) if mixed else (0,)):
        start = 5 + 2 * end * 496
        leading = cone(linear[:, 3 * end * 31:(3 * end + 1) * 31],
                       second[:, 4 * end], second[:, start:start + 496])
        expect(leading, 31, [[0]])


def first_residue(model):
    _, scaled = family(model, 0, (1, 1))
    sources = quadratic_and_cubic(scaled, 2, 5, 2, n=N)
    shifted = [(shear(f, t, 0, (24,), 2), t) for f, t in sources]
    line = [(shear(f, t, 12, (31,), 2), t) for f, t in shifted]
    restrictions = row_basis(quartic_jets(line, N, (0, 12, *PARAMETERS), 2, order=0)[:, 35:])
    target = np.eye(35, dtype=int)[monomials(4, 4).index((1, 1, 1, 1))]
    assert len(row_basis(np.vstack((restrictions, target)))) == len(restrictions)
    point_test(shifted, 2, 0, [])
    print('P excluded whenever both center displacements have valuation at least 1/2.', flush=True)


def second_residue(model):
    _, scaled = family(model, 3, (1, 1))
    sources = quadratic_and_cubic(scaled, 2, 5, 2, n=N)
    line_test(sources, mixed=False)
    full_cone = cone_at_point(sources, (28,), 2, n=N)
    expected = np.eye(N + 1, dtype=int)[[1, 34]]
    assert len(full_cone) == 1 and np.array_equal(full_cone[0].T, expected)
    fourth = rescale(scaled, (0, 28, *PARAMETERS), 4, 11, n=N)
    point_test(quadratic_and_cubic(fourth, 4, 7, 4, n=N), 4, 0, [[None]])
    eighth = rescale(fourth, (0, *PARAMETERS), 8, 12, n=N)
    point_test(quadratic_and_cubic(eighth, 8, 8, 5, n=N), 8, 0, [])
    print('Q with both valuations at least 1/2 forces the second strictly above 1/2.', flush=True)

    raw, scaled = family(model, 3, (1, 2))
    sources = quadratic_and_cubic(scaled, 2, 5, 2, n=N)
    line_test(sources, mixed=True)
    fourth = rescale(scaled, (0, 28, *PARAMETERS), 4, 10, n=N)
    sources = quadratic_and_cubic(fourth, 4, 7, 4, n=N)
    point_test(sources, 4, 0, [])
    point_test(sources, 4, 28, [[7, 21]])
    eighth = rescale(fourth, (28, *PARAMETERS), 8, 12, n=N)
    point_test(quadratic_and_cubic(eighth, 8, 8, 5, n=N), 8, 7, [[0]], translate=(21,))
    exclude_weights(raw)


def main():
    model = integral_model()
    special_plane(model)
    first_residue(model)
    second_residue(model)
    print('All geometric fibers on the section over centers of ramification index at most two are empty.')


if __name__ == '__main__':
    main()
