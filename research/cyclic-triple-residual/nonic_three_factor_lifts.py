"""Exclude all five specializations at absolute ramification index at most three."""
from itertools import combinations, product

import numpy as np

from nonic_binary_macaulay import divided_span, integer_products, monomials


# Encode a+b*w by a+2*b, with w^2=w+1 in the residue field.
PRODUCT = np.array([[0,0,0,0], [0,1,2,3], [0,2,3,1], [0,3,1,2]], dtype=np.uint8)
INVERSE = np.array([0,1,3,2], dtype=np.uint8)


def matmul(left, right):
    a, b = left % 2, left // 2
    c, d = right % 2, right // 2
    cross = b @ d
    return ((a @ c + cross) % 2) + 2*((a @ d + b @ c + cross) % 2)


def echelon(matrix):
    rows = matrix.copy()
    pivots = []
    for j in range(rows.shape[1]):
        i = len(pivots)
        hits = np.flatnonzero(rows[i:, j])
        if len(hits):
            other = i+hits[0]
            rows[[i, other]] = rows[[other, i]]
            rows[i] = PRODUCT[INVERSE[rows[i, j]], rows[i]]
            active = np.flatnonzero(rows[:, j])
            active = active[active != i]
            rows[active] ^= PRODUCT[rows[active, j, None], rows[i]]
            pivots.append(j)
    return rows[:len(pivots)], pivots


def kernel(matrix):
    rows, pivots = echelon(matrix)
    n = matrix.shape[1]
    free = [j for j in range(n) if j not in pivots]
    change = np.zeros((n, len(free)), dtype=np.uint8)
    change[free] = np.eye(len(free), dtype=np.uint8)
    change[pivots] = rows[:, free]
    return change


def restrict(quadrics, change):
    n, k = change.shape
    i, j = np.triu_indices(n)
    upper = np.zeros((len(quadrics), n, n), dtype=np.uint8)
    upper[:, i, j] = quadrics
    transformed = matmul(matmul(change.T, upper), change)
    i, j = np.triu_indices(k)
    return transformed[:, i, j] ^ ((i != j)*transformed[:, j, i])


def force_squares(quadrics, n):
    change = np.eye(n, dtype=np.uint8)
    while n:
        i, j = np.triu_indices(n)
        mixed = np.flatnonzero(i != j)
        order = np.r_[mixed, np.flatnonzero(i == j)]
        rows, pivots = echelon(quadrics[:, order])
        first = sum(p < len(mixed) for p in pivots)
        # Squaring and square root agree on F_4; both fix 0 and interchange w and w+1.
        laws = INVERSE[rows[first:, len(mixed):]]
        if not len(laws):
            break
        smaller = kernel(laws)
        change = matmul(change, smaller)
        quadrics = restrict(quadrics, smaller)
        n = smaller.shape[1]
    return change


def taylor_data(point, coefficients, degree):
    n = len(point)
    terms = np.array(monomials(n, degree))
    pairs = monomials(n, 2)
    index = {term: j for j, term in enumerate(pairs)}
    # Evaluate integer lifts in Z[w]/(w^2+w+1), keeping F(point) modulo four.
    p = point.astype(np.int64)
    const, slope = np.ones(len(terms), dtype=np.int64), np.zeros(len(terms), dtype=np.int64)
    for column in terms.T:
        a, b = p[column] % 2, p[column] // 2
        const, slope = const*a-slope*b, const*b+slope*a-slope*b
    const, slope = coefficients @ const % 4, coefficients @ slope % 4
    assert not np.any((const | slope) % 2)
    half_value = (const//2+2*(slope//2)).astype(np.uint8)

    def remaining(omit):
        value = np.ones(len(terms), dtype=np.uint8)
        for j in range(degree):
            if j not in omit:
                value = PRODUCT[value, point[terms[:, j]]]
        return value

    first = np.zeros((len(terms), n), dtype=np.uint8)
    second = np.zeros((len(terms), len(pairs)), dtype=np.uint8)
    ids = np.arange(len(terms))
    for j in range(degree):
        first[ids, terms[:, j]] ^= remaining((j,))
    for i, j in combinations(range(degree), 2):
        dest = [index[tuple(pair)] for pair in terms[:, [i, j]]]
        second[ids, dest] ^= remaining((i, j))
    return matmul(coefficients % 2, first), matmul(coefficients % 2, second), half_value


def polar(quadrics, left, right):
    i, j = np.triu_indices(left.shape[0])
    products = (PRODUCT[left[i, :, None], right[j, None, :]]
                ^ PRODUCT[left[j, :, None], right[i, None, :]])
    values = matmul(quadrics, products.reshape(len(i), -1))
    return values.reshape(len(quadrics), left.shape[1], right.shape[1])


def cubic_substitution(change):
    terms = np.array(monomials(change.shape[0], 3))
    k = change.shape[1]
    target = monomials(k, 3)
    positions = {term: j for j, term in enumerate(target)}
    values = np.zeros((len(terms), len(target)), dtype=np.uint8)
    for i, j, h in product(range(k), repeat=3):
        pair = PRODUCT[change[terms[:, 0], i], change[terms[:, 1], j]]
        values[:, positions[tuple(sorted((i, j, h)))]] ^= PRODUCT[pair, change[terms[:, 2], h]]
    return values


def index_three_test(first, second, half_value, tangent, anchor_index, cubics, nquadrics):
    # The first digit s lies in the tangent kernel. At order two, H(s) lies
    # in the image of J. Square relations on these equations further restrict s.
    rows, pivots = echelon(np.column_stack((first, restrict(second, tangent))))
    n = first.shape[1]
    equations = rows[np.asarray(pivots) >= n, n:]
    directions = matmul(tangent, force_squares(equations, tangent.shape[1]))
    k = directions.shape[1]
    values = restrict(second, directions)

    # For any genuine first digit, solve J*t0=H(s) on independent rows and
    # columns. Any second digit differs from this particular solution by a
    # tangent vector. The anchor stays fixed.
    free = [i for i in range(n) if i != anchor_index]
    _, independent = echelon(first[:, free])
    columns = np.array(free)[independent]
    _, selected = echelon(first[:, columns].T)
    rank = len(columns)
    solved, _ = echelon(np.column_stack((first[selected][:, columns], values[selected])))
    particular = np.zeros((n, values.shape[1]), dtype=np.uint8)
    particular[columns] = solved[:, rank:]

    terms = monomials(k, 3)
    positions = {term: i for i, term in enumerate(terms)}
    # C(s) vanishes for quadratic equations; for cubics it is their top degree.
    third = np.vstack((np.zeros((nquadrics, len(terms)), dtype=np.uint8),
                       matmul(cubics % 2, cubic_substitution(directions))))
    correction = polar(second, directions, particular)
    for i in range(k):
        for j, pair in enumerate(monomials(k, 2)):
            third[:, positions[tuple(sorted((i,)+pair))]] ^= correction[:, i, j]
    mixed = polar(second, directions, tangent).reshape(len(first), -1)
    span = np.column_stack((first, mixed, third))
    rank = len(echelon(span)[1])
    augmented = len(echelon(np.column_stack((span, half_value)))[1])
    return k, rank, augmented


def check_known_lifts():
    # In coordinates [x,y,z], verify that x*z=0 and y^3=2*x^3 retain the
    # explicit point [1,cuberoot(2),0]. Check the square-root example separately.
    p = np.array([1, 0, 0], dtype=np.uint8)
    q = np.zeros((1, 6), dtype=np.uint8)
    q[0, monomials(3, 2).index((0, 2))] = 1
    c = np.zeros((1, 10), dtype=np.uint8)
    c[0, [0, monomials(3, 3).index((1, 1, 1))]] = [2, 1]
    data = [taylor_data(p, matrix, d) for d, matrix in ((2, q), (3, c))]
    first, second, half = (np.concatenate(pair) for pair in zip(*data))
    tangent = kernel(np.vstack((first, p)))
    _, rank, augmented = index_three_test(first, second, half, tangent, 0, c, 1)
    assert rank == augmented
    q[0] = 0
    q[0, [0, monomials(3, 2).index((1, 1))]] = [2, 1]
    first, second, half = taylor_data(p, q, 2)
    y = np.array([0, 1, 0], dtype=np.uint8)
    i, j = np.triu_indices(3)
    assert not matmul(first, y).any()
    assert np.array_equal(matmul(second, PRODUCT[y[i], y[j]]), half)


def exclude_near_lifts(basis, points):
    check_known_lifts()
    quadrics = np.array([[c % 4 for c in row] for row in basis], dtype=np.uint8)
    rows, width = integer_products(basis, 25, 3, 4)
    lifts = divided_span(rows, (690, 698, 700), keep_mod_four=True)
    def unpack(row):
        buffer = row.to_bytes((width+7)//8, 'little')
        return np.unpackbits(np.frombuffer(buffer, dtype=np.uint8), bitorder='little')[:width]
    cubics = np.array([unpack(low)+2*unpack(high) for low, high in lifts], dtype=np.uint8)
    index_three_ranks = []
    for point in sorted(points):
        point = np.asarray(point, dtype=np.uint8)
        data = [taylor_data(point, coefficients, d) for d, coefficients in ((2, quadrics), (3, cubics))]
        first, second, half_value = (np.concatenate(pair) for pair in zip(*data))
        anchor = np.eye(25, dtype=np.uint8)[np.flatnonzero(point)[0]]
        tangent = kernel(np.vstack((first, anchor)))
        n = tangent.shape[1]
        matrix = np.column_stack((first, restrict(second, tangent), half_value))
        rows, pivots = echelon(matrix)
        residual = rows[np.asarray(pivots) >= 25, 25:]
        # Last variable h homogenizes the affine Taylor equations. A lift requires h=1.
        i, j = np.triu_indices(n+1)
        conditions = np.zeros((len(residual), len(i)), dtype=np.uint8)
        conditions[:, j < n] = residual[:, :-1]
        conditions[:, -1] = residual[:, -1]
        remaining = force_squares(conditions, n+1)
        assert not remaining[-1].any()
        index_three_ranks.append(index_three_test(first, second, half_value, tangent,
                                                  np.flatnonzero(point)[0], cubics, len(quadrics)))
    assert index_three_ranks == [(2, 10, 11), (4, 20, 21), (5, 13, 14), (3, 13, 14), (3, 13, 14)]
    print('Each of the five points requires absolute ramification index at least four.', flush=True)
