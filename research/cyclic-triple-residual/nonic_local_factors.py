"""Test whether the local factors of the three-hyperplane denominator model survive at 2."""
from functools import lru_cache
from math import comb

import numpy as np

from nonic_binary_macaulay import divided_span, integer_products, monomials, restriction
from nonic_common_field import coefficient_system
from nonic_dyadic_denominators import primitive_basis, transform_quadrics
from nonic_eight_strata import branch_chart
from nonic_local_curve import first_binary_test
from nonic_local_pencil import index_seven_pencil, pencil_test
from nonic_local_series import filtered_relations
from nonic_three_factor_finite import physical_coordinates
from nonic_three_factor_lifts import PRODUCT, echelon, force_squares, kernel, matmul
from nonic_varying_cubic_obstruction import rational_quadrics


def lift_coefficients(basis, degree, ranks, selection, bits=6):
    products, width = integer_products(basis, 25, degree, bits+2)
    lifts = divided_span(products, ranks, lift_bits=bits)

    def unpack(value):
        buffer = value.to_bytes((width+7)//8, 'little')
        return np.unpackbits(np.frombuffer(buffer, dtype=np.uint8), bitorder='little')[:width]

    return np.array([sum(unpack(x) << j for j, x in enumerate(lifts[i])) for i in selection], dtype=np.uint8)


def translated_equations(point, generators):
    n = len(point)
    anchor = np.flatnonzero(point)[0]

    @lru_cache(None)
    def translated(term):
        if not term:
            return {(): 1}
        row = {}
        i = term[-1]
        for m, c in translated(term[:-1]).items():
            if point[i]:
                row[m] = row.get(m, 0) ^ int(PRODUCT[c, point[i]])
            if i != anchor:
                key = m + (i-int(i > anchor),)
                row[key] = row.get(key, 0) ^ c
        return {m: c for m, c in row.items() if c}

    equations = []
    for degree, coefficients in generators:
        terms = monomials(n, degree)
        a, b = np.ones(len(terms), dtype=np.int64), np.zeros(len(terms), dtype=np.int64)
        for indices in np.array(terms).T:
            x, y = point[indices].astype(np.int64) % 2, point[indices].astype(np.int64) // 2
            a, b = a*x-b*y, a*y+b*x-b*y
        c, e = coefficients @ a % 4, coefficients @ b % 4
        assert not np.any((c | e) % 2)
        tags = (c//2 + 2*(e//2)).tolist()
        for tag, row in zip(tags, coefficients):
            poly = {}
            for i in np.flatnonzero(row % 2):
                for m, v in translated(terms[i]).items():
                    poly[m] = poly.get(m, 0) ^ v
            assert not poly.get((), 0)
            equations.append((tag, {m: v for m, v in poly.items() if v}))
    return equations


def tangent_directions(equations, n):
    jac = np.array([[r.get((i,), 0) for i in range(n)] for _, r in equations], dtype=np.uint8)
    tangent = kernel(jac)
    quadrics = filtered_relations(equations, tangent, 2)
    k = tangent.shape[1]
    i, j = np.triu_indices(k+1)
    homogeneous = np.zeros((len(quadrics), len(i)), dtype=np.uint8)
    homogeneous[:, j < k] = quadrics[:, :-1]
    homogeneous[:, -1] = quadrics[:, -1]
    assert not force_squares(homogeneous, k+1)[-1].any()
    return matmul(tangent, force_squares(quadrics[:, :-1], k))


def physical_residue(a, b=0):
    return np.array([((a >> i) & 1) + 2*((b >> i) & 1) for i in range(25)], dtype=np.uint8)


def special_fiber_lengths(generators):
    for mask, expected in ((573520, [1, 14, 87, 313, 727]), (4902984, [1, 10, 48, 151, 356])):
        rows = translated_equations(physical_residue(mask), generators)
        # In the special fiber the divided constant is discarded. Use the full
        # Jacobian kernel at every degree, retaining the complete initial forms.
        rows = [(0, poly) for _, poly in rows]
        jac = np.array([[poly.get((i,), 0) for i in range(24)] for _, poly in rows], dtype=np.uint8)
        tangent = kernel(jac)
        n = tangent.shape[1]
        dimensions = [1, n]
        for degree in (2, 3, 4):
            forms = filtered_relations(rows, tangent, degree)
            assert not forms[:, -1].any()
            dimensions.append(comb(n+degree-1, degree)-len(forms))
        assert dimensions == expected
        print(f'Binary point {mask}: special-fiber length modulo the fifth power is {sum(dimensions)}.', flush=True)


def conjugate_test(generators):
    # The residue point and its conjugate form one closed point. Check the representative
    # with w in physical coordinate 4. The residue field embeds in its unramified lift.
    point = physical_residue(1724488, 1724496)
    equations = translated_equations(point, generators)
    space = tangent_directions(equations, 24)
    assert space.shape == (24, 2)
    fourth = filtered_relations(equations, space, 4)
    assert np.array_equal(fourth, np.eye(6, dtype=np.uint8)[[4, 5]])
    sixth = filtered_relations(equations, space[:, :1], 6)
    assert np.array_equal(sixth, np.eye(2, dtype=np.uint8))
    print('Conjugate residue factor has zero characteristic-zero rank.', flush=True)


def binary_tests(generators, extra, full):
    for a, k in ((1081344, 1), (573520, 2)):
        equations = translated_equations(physical_residue(a), generators)
        directions = tangent_directions(equations, 24)
        assert directions.shape[1] == k
        if a == 1081344:
            first_binary_test(full, physical_residue(a), directions, tangent_directions)
        else:
            pencil_test(full, physical_residue(a), directions, tangent_directions)

    equations = translated_equations(physical_residue(4902984), extra)
    directions = tangent_directions(equations, 24)
    assert directions.shape[1] == 4
    fourth = filtered_relations(equations, directions, 4)
    assert np.array_equal(fourth[-1], np.eye(36, dtype=np.uint8)[-1])
    # After the pure tag forces r < 1/4, every quartic must vanish on the direction.
    change = np.eye(4, dtype=np.uint8)
    rows = fourth[:, :-1]
    for expected in ([[1, 0, 0, 0]], [[1, 1, 0]]):
        k = change.shape[1]
        terms = monomials(k, 4)
        pure = [i for i, m in enumerate(terms) if m[0] == m[-1]]
        mixed = [i for i in range(len(terms)) if i not in pure]
        reduced, pivots = echelon(rows[:, mixed+pure])
        laws = reduced[sum(p < len(mixed) for p in pivots):, len(mixed):]
        assert np.array_equal(laws, expected)
        smaller = kernel(laws)
        rows = matmul(rows, restriction(smaller, 4))
        change = matmul(change, smaller)
    assert change.shape == (4, 2)
    plane = matmul(directions, change)
    sixth = filtered_relations(equations, plane, 6)
    assert np.array_equal(sixth, np.eye(8, dtype=np.uint8)[[-1]])
    print('Binary point 4902984: every lift requires ramification index at least seven.', flush=True)
    index_seven_pencil(full, physical_residue(4902984), plane)


def factor_test(basis):
    quadrics = np.array([[c % 256 for c in r] for r in basis], dtype=np.uint8)
    cubics = lift_coefficients(basis, 3, (690, 698, 700), range(690, 700), bits=8)
    quartics = lift_coefficients(basis, 4, (8485, 8659, 8722),
                                 range(8485, 8722), bits=8)
    generators = [(2, quadrics), (3, cubics), (4, quartics[[208, 222]])]
    conjugate_test(generators)
    full = [(2, quadrics), (3, cubics), (4, quartics)]
    binary_tests(generators, [(2, quadrics), (3, cubics), (4, quartics[[191, 193, 224]])], full)
    special_fiber_lengths(full)


def main():
    # The explicit ramified point x^6=2, y=x+x^2 must survive the sixth-order test.
    line = np.ones((2, 1), dtype=np.uint8)
    control = [(0, {(0,): 1, (1,): 1, (1, 1): 1}), (1, {(1,)*6: 1})]
    assert np.array_equal(filtered_relations(control, line, 6), [[1, 1]])
    incompatible = control+[(0, {(1,)*6: 1})]
    assert np.array_equal(filtered_relations(incompatible, line, 6), np.eye(2, dtype=np.uint8))
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    _, chart, _ = branch_chart(7)
    global_quadrics = rational_quadrics(third+fourth, n, (6468, 1813, 28))
    local = primitive_basis(transform_quadrics(global_quadrics, chart))
    basis = primitive_basis(transform_quadrics(local, physical_coordinates(chart)))
    factor_test(basis)


if __name__ == '__main__':
    main()
