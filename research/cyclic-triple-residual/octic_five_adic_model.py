"""Test all unramified lifts of the independent X1,Y1 shear denominator plane at five."""
from itertools import combinations_with_replacement

import numpy as np

from octic_dyadic_model import integral_basis, polar_matrices, substitute
from octic_equations import coefficients, load_lift, monomial_fields, ordinary_blocks, ordinary_equations
from octic_source_lift import algebra

P = 5


def reduced_rows(matrix):
    rows, pivots = algebra.echelon(matrix, reduced=True, prime=P)
    return rows[:len(pivots)], pivots


def kernel(matrix):
    rows, pivots = reduced_rows(matrix)
    free = sorted(set(range(matrix.shape[1])) - set(pivots))
    basis = np.zeros((matrix.shape[1], len(free)), dtype=np.int64)
    basis[free] = np.eye(len(free), dtype=np.int64)
    basis[pivots] = -rows[:, free] % P
    return basis


def denominator_model(keep=3):
    D, N, _ = load_lift()
    weight = (0, 0, 0)
    all_fields = monomial_fields(3, weight)
    # The integral denominator parametrization is primitive at five, before Euler reduction.
    columns = [coefficients(D), *[algebra.shifted(algebra.gradient[i], m) for i, m in all_fields]]
    assert len(reduced_rows(algebra.basis_matrix(columns))[1]) == len(columns) == 40
    fields = monomial_fields(3, weight, remove_euler=True)
    shear = [i+1 for i, (j, m) in enumerate(fields) if j in (1, 4) and not (m[1] or m[4])]
    assert shear == [6, 12, 13, 26, 30]
    rows, rank = ordinary_equations(ordinary_blocks(fields, D, N))
    assert rank == 1420 and len(rows) == 62
    forms = integral_basis(rows, 140, keep, prime=P)
    assert len(reduced_rows(forms)[1]) == 62
    return forms, shear


def second_digit(forms, point):
    """Return the affine first-digit parametrization and the projected second-digit equations on its affine chart."""
    a = np.flatnonzero(point)[0]
    assert point[a] == 1
    rest = np.arange(len(point)) != a
    J = (polar_matrices(forms, len(point)) @ point)[:, rest]
    const = substitute(forms, point[:, None], P**3)[:, 0]
    assert not (const % P).any()
    solved, pivots = reduced_rows(np.column_stack((J, -(const // P))))
    if J.shape[1] in pivots:
        return None
    v = np.zeros(J.shape[1], dtype=np.int64)
    v[pivots] = solved[:, -1]
    K = kernel(J)
    n = K.shape[1] + 1
    change = np.zeros((len(point), n), dtype=np.int64)
    change[rest] = np.column_stack((v, K))
    quadratic = substitute(forms, change, P)
    defect = const + P * (J @ v)
    assert not (defect % P**2).any() and not (J @ K % P).any()
    quadratic[:, 0] += defect // P**2
    quadratic[:, 1:n] += (J @ K) // P
    return change, kernel(J.T).T @ quadratic % P


def verify():
    forms, shear = denominator_model()
    n = 36
    index = {m: i for i, m in enumerate(combinations_with_replacement(range(n), 2))}
    pairs = list(combinations_with_replacement(range(5), 2))
    plane = forms[:, [index[shear[i], shear[j]] for i, j in pairs]]
    expected = np.zeros((7, len(pairs)), dtype=np.int64)
    for row, m in enumerate(((0, 1), (0, 2), (0, 3), (1, 4), (2, 3), (2, 4), (3, 4))):
        expected[row, pairs.index(m)] = 1
    expected[1, pairs.index((1, 2))] = 3
    assert np.array_equal(reduced_rows(plane)[0], expected)
    # These seven quadrics cut out two coordinate lines and the isolated p2 point.
    polar = polar_matrices(forms, n)
    for i, j, surviving in ((0, 4, True), (1, 3, False)):
        a, b = shear[i], shear[j]
        raw = forms[:, [index[a, a], index[a, b], index[b, b]]]
        assert not (raw % P).any()
        derivatives = np.column_stack((polar[:, :, a], polar[:, :, b]))
        defects = kernel(derivatives.T).T @ (raw // P) % P
        expected = np.eye(3, dtype=np.int64)[int(surviving):]
        assert np.array_equal(reduced_rows(defects)[0], expected)

    isolated = shear[2]
    const = forms[:, index[isolated, isolated]]
    assert not (const % P).any()
    assert (kernel(polar[:, :, isolated].T).T @ (const // P) % P).any()
    print('On the shear plane only the pure X2-cubic direction can lift to 25.')

    change, remaining = second_digit(forms, np.eye(n, dtype=np.int64)[shear[0]])
    assert change.shape == (36, 20)
    # Monomials divisible by the homogenizer h are in the first 20 columns.
    linear = kernel(remaining[:, 20:].T).T @ remaining[:, :20] % P
    affine_constraints, _ = reduced_rows(linear)
    assert len(affine_constraints) == 3
    assert np.array_equal(affine_constraints[0], np.eye(1, 20, dtype=np.int64)[0])
    print('At the remaining point the projected second digit implies 1 = 0 modulo five.')


if __name__ == '__main__':
    verify()
