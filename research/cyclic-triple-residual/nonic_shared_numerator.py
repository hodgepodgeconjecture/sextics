"""Necessary local equations for one numerator shared by both protected identities."""

from math import lcm
import numpy as np
from sympy import denom
from nonic_binary_macaulay import monomials
from nonic_field_elimination import substitute, linear_consequences, primitive
from nonic_local_factors import translated_equations, tangent_directions, physical_residue
from nonic_local_curve import centered_jets
from nonic_local_series import filtered_relations
from nonic_three_factor_lifts import kernel, echelon, force_squares
from nonic_three_factor_finite import numerator_gate


def affine_equations(equations, width):
    # In this chart u_28 is column 25. Keep the scale of every other free coordinate.
    numerator_gate(equations, width, 25)
    gate = [{i: 1} if i < 25 else ({} if i == 25 else {i - 1: 1}) for i in range(width)]
    gated = substitute(equations, gate)
    linear, pivots, rank = linear_consequences(gated, width - 2)
    assert (tuple(pivots), rank) == ((24, 25, 27), 1829)
    assert not any(linear[:, :24]) and not any(linear[:, -1])
    free = [i for i in range(width - 1) if i - 1 not in pivots]
    embedding = [{} for _ in range(width - 1)]
    for j, i in enumerate(free):
        embedding[i] = {j: 1}
    for k, pivot in enumerate(pivots):
        embedding[pivot + 1] = {
            j: -linear[k, i - 1] for j, i in enumerate(free) if i and linear[k, i - 1]
        }
    result = []
    for row in gated:
        terms = {}
        for (i, j), coefficient in row.items():
            for a, x in embedding[i].items():
                for b, y in embedding[j].items():
                    key = tuple(sorted((a, b)))
                    terms[key] = terms.get(key, 0) + coefficient * x * y
        scale = lcm(*(int(denom(v)) for v in terms.values()))
        reduced = primitive({k: int(scale * v) for k, v in terms.items()})
        if reduced:
            result.append(reduced)
    assert (len(result), len(free)) == (1833, 252)
    return result


def primitive_rows(values, bits):
    """Keep integral row consequences, tracking precision after every division by two."""
    shape = values.shape
    rows = values.reshape(len(values), -1).astype(np.uint32, copy=True)
    pivots = {}
    kept = []
    precision = []
    for row in rows:
        valid = bits
        while valid:
            odd = np.flatnonzero(row & 1)
            if not len(odd):
                if not row.any():
                    break
                row >>= 1
                valid -= 1
                continue
            j = odd[0]
            if j not in pivots:
                row *= np.uint32(pow(int(row[j]), -1, 1 << 32))
                pivots[j] = (row, valid)
                kept.append(row)
                precision.append(valid)
                break
            earlier, known = pivots[j]
            valid = min(valid, known)
            row -= row[j] * earlier
    return np.stack(kept).reshape(-1, *shape[1:]), min(precision)


def source_tensor(equations, change):
    rows = affine_equations(equations, 256)
    n, k = 25, 227
    linear = np.zeros((len(rows), n, k), np.uint32)
    quadratic = np.zeros((len(rows), n, n), np.uint32)
    for r, terms in enumerate(rows):
        for (i, j), c in terms.items():
            assert i < n
            if j < n:
                quadratic[r, i, j] = int(c) % (1 << 32)
            else:
                linear[r, i, j - n] = int(c) % (1 << 32)
    transform = np.array([[int(c) % (1 << 32) for c in row] for row in change], np.uint32)
    linear = (linear.transpose(0, 2, 1) @ transform).transpose(0, 2, 1)
    quadratic = transform.T @ quadratic @ transform
    i, j = np.triu_indices(n)
    quadratic = quadratic[:, i, j] + (i != j) * quadratic[:, j, i]
    packed, bits = primitive_rows(np.column_stack((linear.reshape(len(rows), -1), quadratic)), 32)
    linear = packed[:, : n * k].reshape(-1, n, k)
    quadratic = packed[:, n * k :]
    assert packed.shape[0] == 1829 and bits >= 4
    # Enlarge only the nuisance lattice. Every old integral column is in the new span.
    linear, bits = primitive_rows(linear.transpose(2, 1, 0), bits)
    assert len(linear) == k and bits >= 3
    return (linear.transpose(2, 1, 0) % 2).astype(np.uint8), (quadratic % 2).astype(np.uint8)


def right_solve(matrix, rhs):
    rows, pivots = echelon(np.column_stack((matrix, rhs)))
    assert all(j < matrix.shape[1] for j in pivots)
    solution = np.zeros((matrix.shape[1], rhs.shape[1]), np.uint8)
    solution[pivots] = rows[:, matrix.shape[1] :]
    assert np.array_equal(matrix @ solution % 2, rhs)
    return solution


def rank(matrix):
    return len(echelon(matrix)[1])


def first_plane(generators):
    point = physical_residue(4902984)
    _, quartics = generators[-1]
    small = generators[:2] + [(4, quartics[[191, 193, 224]])]
    # The degree-four and degree-six restrictions proved in nonic_local_factors.py.
    tangent = tangent_directions(translated_equations(point, small), 24)
    restriction = np.array([[0, 0], [1, 0], [1, 0], [0, 1]], np.uint8)
    plane, _ = echelon((tangent @ restriction % 2).T)
    anchor = np.flatnonzero(point)[0]
    return point, np.insert(plane, anchor, 0, axis=1)


def affine_scale(jets, jacobian, normal, free):
    """The difference z[0]-z[7] vanishes through physical degree four."""
    # In the centered chart z=p+t*d+t*y, these are the first digits of (t,w,y).
    s = normal
    coord = 2 + free.index(7)
    unit = np.eye(25, dtype=np.uint8)[:, coord : coord + 1]
    weights = right_solve(jacobian.T, unit)[:, 0]
    # Treat (1,a,b) as homogeneous indeterminates. Accumulate coefficients of H(s),
    # u*polar_H(s,.) and u*C3(s), where u*J picks out this coordinate.
    from collections import defaultdict

    quadratic = defaultdict(lambda: np.zeros(len(jets), np.uint8))
    polar = np.zeros((3, 25), np.uint8)
    cubic = defaultdict(int)
    for row, (_, terms) in enumerate(jets):
        for m in terms:
            if len(m) == 2:
                i, j = m
                if weights[row]:
                    polar[:, j] ^= s[i]
                    polar[:, i] ^= s[j]
                for a in np.flatnonzero(s[i]):
                    for b in np.flatnonzero(s[j]):
                        quadratic[tuple(sorted((a, b)))][row] ^= 1
            elif len(m) == 3 and weights[row]:
                i, j, k = m
                for a in np.flatnonzero(s[i]):
                    for b in np.flatnonzero(s[j]):
                        for c in np.flatnonzero(s[k]):
                            cubic[tuple(sorted((a, b, c)))] ^= 1
    # u*H(s)=0 gives the cubic physical digit. Solve lambda(s) J=u*polar_H(s,.)
    # and compare lambda(s)*H(s) with u*C3(s) for the fourth physical digit.
    multiplier = right_solve(jacobian.T, polar.T).T
    for pair, coeff in quadratic.items():
        assert (weights @ coeff) % 2 == 0
        for j in range(3):
            cubic[tuple(sorted((*pair, j)))] ^= int(multiplier[j] @ coeff % 2)
    assert not any(cubic.values())
    print(
        "The normalized affine scale z[0]-z[7] is divisible by t^5 at indices 8 through 12.", flush=True
    )


def second_coefficients(generators, point, direction, free):
    jets = centered_jets(generators, point, 0, [direction], 6, 3, bits=4)
    jacobian = np.array([[row.get((i,), 0) for i in range(25)] for _, row in jets], np.uint8)
    tangent = kernel(jacobian)
    quadrics = filtered_relations(jets, tangent, 2)
    space = tangent @ force_squares(quadrics[:, :-1], tangent.shape[1]) % 2
    assert space.shape == (25, 5)
    cubics = filtered_relations(jets, space, 3)
    terms = monomials(5, 3)
    expected = np.zeros(len(terms) + 1, np.uint8)
    for j in np.flatnonzero(space[0]):
        for i in (2, 3):
            expected[terms.index(tuple(sorted((j, i, i))))] ^= 1
    assert np.array_equal(cubics[0], expected)
    # t / t = 1, w / t reduces to zero and the cubic forces s2+s3=0.
    constraints = np.array([space[0], space[1], [0, 0, 1, 1, 0]], np.uint8)
    origin = right_solve(constraints, np.array([[1], [0], [0]], np.uint8))
    normal = space @ np.column_stack((origin, kernel(constraints))) % 2
    h = np.zeros((25, 3), np.uint8)
    h[free] = normal[2:]
    assert np.array_equal(h[:, 0], np.eye(25, dtype=np.uint8)[[4, 12, 14]].sum(axis=0))
    assert not h[7].any() and point[0] == point[7] and direction[0] == direction[7]
    affine_scale(jets, jacobian, normal, free)
    return h


def unit_block(matrix):
    """Coordinates for a unit minor, its inverse, its left annihilator and its kernel."""
    _, cols = echelon(matrix)
    _, rows = echelon(matrix[:, cols].T)
    inverse = right_solve(matrix[rows][:, cols], np.eye(len(cols), dtype=np.uint8))
    return kernel(matrix), kernel(matrix.T).T, cols, rows, inverse


def third_test(linear, quad, point, direction, h):
    """Calculate the residual rank symbolically in a, b and every third coefficient."""
    i, j = np.triu_indices(25)

    def polar(x, y):
        return quad @ ((x[i] * y[j]) ^ (y[i] * x[j])) % 2

    def derivative(s):
        return np.column_stack((s @ linear % 2, polar(point, s)))

    # For A(t)=[L(z)|q(z)], the lists for A2 and A3 follow coefficients 1,a,b.
    constant = np.column_stack((point @ linear % 2, quad @ (point[i] * point[j]) % 2))
    first = derivative(direction)
    second = [derivative(s) for s in h.T]
    second[0][:, -1] ^= quad @ (direction[i] * direction[j]) % 2
    null, left, cols, rows, inverse = unit_block(constant)
    first_correction = inverse @ ((first @ null)[rows] % 2) % 2
    first_remainder = left @ (first @ null % 2) % 2
    null1, left1, cols1, rows1, inverse1 = unit_block(first_remainder)
    unprojected = [m @ null % 2 for m in second]
    unprojected[0] ^= first[:, cols] @ first_correction % 2
    second_remainder = [left @ m % 2 for m in unprojected]
    leading = [left1 @ (m @ null1 % 2) % 2 for m in second_remainder]
    assert (null.shape[1], null1.shape[1], rank(leading[0])) == (18, 8, 6)
    assert not leading[1].any() and np.array_equal(leading[0], leading[2])

    def residual(exceptional):
        # The current residual constant is (1+b)G. Its kernels do not depend on
        # the nonzero scalar. If b=1 the whole matrix already vanishes to higher order.
        if exceptional:
            right = null1
            outer_left = left1
        else:
            right = null1 @ kernel(leading[0]) % 2
            outer_left = kernel(leading[0].T).T @ left1 % 2
        outer = outer_left @ left % 2
        inner = null @ right % 2
        powers = [(0, 0), (1, 0), (0, 1)]
        coeff = {}

        def accumulate(power, value):
            coeff[power] = coeff.get(power, 0) ^ value

        # First Schur complement through degree three. The remaining linear k
        # term is calculated separately below.
        for power, s, a2, v in zip(powers, h.T, second, unprojected, strict=True):
            a3 = np.zeros_like(constant)
            a3[:, -1] = polar(direction, s)
            base = (
                (a3 @ null)
                ^ (a2[:, cols] @ first_correction)
                ^ (first[:, cols] @ (inverse @ v[rows] % 2))
            )
            accumulate(power, outer @ (base @ right % 2) % 2)
        # The next Schur complement contributes a product of two affine matrices.
        for m_exp, m in zip(powers, second_remainder, strict=True):
            for n_exp, n in zip(powers, second_remainder, strict=True):
                exp = tuple(a + b for a, b in zip(m_exp, n_exp))
                value = (outer_left @ m[:, cols1] % 2) @ (inverse1 @ (n[rows1] @ right % 2) % 2) % 2
                accumulate(exp, value)
        if exceptional:
            coeff = {
                (a, 0): np.bitwise_xor.reduce([v for (i, j), v in coeff.items() if i == a])
                for a in range(3)
            }
        # The physical parameter and projective anchor have fixed third digits.
        digits = [outer @ (derivative(v) @ inner % 2) % 2 for v in np.eye(25, dtype=np.uint8)]
        for fixed in (0, 3):
            digits[fixed] *= 0
        stacked = np.column_stack([*coeff.values(), *digits])
        reduced, _ = echelon(stacked)
        # A constant row reduction on all coefficients commutes with every evaluation.
        # All six possible coefficients in 1,a,b,a²,ab,b² (three at b=1) vanish.
        width = right.shape[1]
        assert not reduced[:, : len(coeff) * width].any()
        return reduced[:, len(coeff) * width :].reshape(-1, 25, width)

    ordinary = residual(False)
    expected = np.zeros((2, 25, 2), np.uint8)
    expected[0, 1, 0] = expected[1, 2, 0] = expected[1, 1, 1] = 1
    assert np.array_equal(ordinary, expected)
    exceptional = residual(True)
    assert exceptional.shape == (15, 25, 8)
    # A triangular 8x8 minor after permuting columns, with determinant k1² k4⁶.
    selected = exceptional[[3, 4, 5, 6, 7, 8, 0, 1]][:, :, [0, 1, 2, 3, 6, 7, 4, 5]]
    for r, digit in enumerate([4] * 6 + [1] * 2):
        assert np.flatnonzero(selected[r, :, r]).tolist() == [digit]
        assert not selected[r, :, r + 1 :].any()
    # These columns also show precisely where this particular rank test drops.
    assert np.flatnonzero(exceptional[:, :, 5].any(axis=0)).tolist() == [1]
    assert np.flatnonzero(exceptional[:, :, 3].any(axis=0)).tolist() == [4]
    print(
        "At b != 1 every common numerator requires k[1]=0. At b=1 it requires k[1]*k[4]=0.", flush=True
    )
    fifth_test(constant, first, derivative, polar, lambda s: quad @ (s[i] * s[j]) % 2, direction, h)


def fifth_test(constant, first, derivative, polar, quad_value, direction, h_family):
    """Test two surviving third coefficients over all fourth and fifth residue digits."""

    def source_column(v):
        value = np.zeros_like(constant)
        value[:, -1] = v
        return value

    def fixed_step(series):
        null, left, cols, rows, inverse = unit_block(series[0])
        correction = [None]
        remainder = []
        for n in range(1, len(series)):
            value = series[n] @ null % 2
            for j in range(1, n):
                value ^= series[j][:, cols] @ correction[n - j] % 2
            correction.append(inverse @ value[rows] % 2)
            remainder.append(left @ value % 2)
        return remainder, (null, left, cols, rows, inverse), correction[1]

    free = [i for i in range(25) if i not in (0, 3)]
    directions = np.eye(25, dtype=np.uint8)[free]
    for a, support in enumerate(([2, 8, 9, 16], [2, 4, 8, 9, 14, 16])):
        h = h_family[:, 0] ^ (a * h_family[:, 1])
        k = np.zeros(25, np.uint8)
        k[support] = 1
        series = [
            constant,
            first,
            derivative(h) ^ source_column(quad_value(direction)),
            derivative(k) ^ source_column(polar(direction, h)),
            source_column(polar(direction, k) ^ quad_value(h)),
            source_column(polar(h, k)),
        ]
        # For fourth digit ell and fifth digit m, track the ell coefficients
        # at orders four and five and the m coefficients at order five.
        fourth = [derivative(v) for v in directions]
        fifth = [source_column(polar(direction, v)) for v in directions]
        new_digit = list(fourth)
        for _ in range(3):
            remainder, (null, left, cols, rows, inverse), x1 = fixed_step(series)
            projected = [v @ null % 2 for v in fourth]
            variations = [inverse @ v[rows] % 2 for v in projected]
            fifth = [
                left @ ((v @ null) ^ (w[:, cols] @ x1) ^ (series[1][:, cols] @ s)) % 2
                for v, w, s in zip(fifth, fourth, variations, strict=True)
            ]
            fourth = [left @ v % 2 for v in projected]
            new_digit = [left @ (v @ null % 2) % 2 for v in new_digit]
            series = remainder
        remainder, (null, left, cols, rows, inverse), x1 = fixed_step(series)
        projected = [v @ null % 2 for v in fourth]
        assert not remainder[0].any() and not any((left @ v % 2).any() for v in projected)
        assert not any((left @ (v @ null % 2) % 2).any() for v in new_digit)
        variations = [inverse @ v[rows] % 2 for v in projected]
        coeff = [remainder[1]]
        for w, v, s in zip(fourth, fifth, variations, strict=True):
            coeff.append(left @ ((v @ null) ^ (w[:, cols] @ x1) ^ (series[1][:, cols] @ s)) % 2)
        for idx, w in enumerate(fourth):
            for j in range(idx + 1):
                product = w[:, cols] @ variations[j] % 2
                if j != idx:
                    product ^= fourth[j][:, cols] @ variations[idx] % 2
                coeff.append(left @ product % 2)
        reduced, _ = echelon(np.column_stack(coeff))
        # First quadratic coefficient is ell[1]^2. All 23 linear coefficients,
        # the constant, and every other quadratic coefficient vanish.
        assert reduced.shape[0] == 1 and np.flatnonzero(reduced[0]).tolist() == [1 + len(free)]
    print(
        "For both specified third coefficients every common numerator also requires fourth digit ell[1]=0.",
        flush=True,
    )


def check_source(generators, equations, width, change):
    assert width == 256
    scale = [int(v) for v in change[0]]
    assert scale[0] and {j for j, v in enumerate(scale) if v} == {0, 7} and scale[0] == -scale[7]
    linear, quad = source_tensor(equations, change)
    point, plane = first_plane(generators)
    d = plane[0] ^ plane[1]
    assert (np.flatnonzero(point)[0], np.flatnonzero(plane[0])[0]) == (3, 0)
    free = [i for i in range(25) if i not in (3, 0)]
    i, j = np.triu_indices(25)
    constant = point @ linear % 2
    source = quad @ (point[i] * point[j]) % 2
    null = kernel(constant)
    left = kernel(constant.T).T
    first_span = np.column_stack([left @ (s @ linear % 2) @ null % 2 for s in plane])
    ranks = (rank(first_span), rank(np.column_stack((first_span, left @ source % 2))))
    assert null.shape == (227, 18) and ranks == (14, 15)
    print("First pole test, ranks", ranks, flush=True)
    h = second_coefficients(generators, point, d, free)
    first = d @ linear % 2
    surviving = null @ kernel(left @ first @ null % 2) % 2
    correction = right_solve(constant, first @ surviving % 2)
    left2 = kernel(np.column_stack((constant, first @ null % 2)).T).T
    matrices = [left2 @ (s @ linear % 2) @ surviving % 2 for s in h.T]
    matrices[0] ^= left2 @ first @ correction % 2
    second_span = np.column_stack(matrices)
    ranks = (rank(second_span), rank(np.column_stack((second_span, left2 @ source % 2))))
    assert surviving.shape == (227, 8) and ranks == (6, 7)
    assert not matrices[1].any() and np.array_equal(matrices[0], matrices[2])
    print("Second pole test, ranks", ranks, flush=True)
    third_test(linear, quad, point, d, h)
