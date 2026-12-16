"""Classify second-order denominator jets on the shear plane at ramification index two."""
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from octic_equations import accumulate, cross, monomial_fields, ordinary_freedom
from octic_fermat_shears import project_row
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, substitute
from octic_source_lift import algebra


def line_obstruction(forms, a, b):
    """Eliminate z_i*z_j and w_j from Jz=0 and Q(z)+Jw+defect=0 on p=e_a+u*e_b."""
    n = 36
    pairs = {m: i for i, m in enumerate(combinations_with_replacement(range(n), 2))}
    J = polar_matrices(forms, n) % P
    derivatives = (J[:, :, a], J[:, :, b])
    raw = forms[:, [pairs[a, a], pairs[a, b], pairs[b, b]]]
    assert not (raw % P).any()
    defect = raw // P % P
    pivots = {}
    for i, quadratic in enumerate(forms % P):
        row = {(int(j), 0): int(quadratic[j]) for j in np.flatnonzero(quadratic)}
        for k, matrix in enumerate(derivatives):
            for j in np.flatnonzero(matrix[i]):
                row[len(pairs) + int(j), k] = int(matrix[i, j])
        for k in np.flatnonzero(defect[i]):
            row[-1, int(k)] = int(defect[i, k])
        project_row(row, pivots)
    for i in range(len(forms)):
        for l in range(n):
            row = {}
            for k, matrix in enumerate(derivatives):
                for j in np.flatnonzero(matrix[i]):
                    row[pairs[min(l, j), max(l, j)], k] = int(matrix[i, j])
            project_row(row, pivots)
    u = sp.Symbol('u')
    equations = [sum(v*u**k for (_, k), v in r) for (j, _), r in pivots.items() if j == -1]
    return list(sp.groebner(equations, u, modulus=P))


def endpoint(forms, a):
    e = np.eye(36, dtype=np.int64)[a]
    J = polar_matrices(forms, 36) @ e
    rest = np.arange(36) != a
    K = kernel(J[:, rest])
    change = np.zeros((36, K.shape[1]), dtype=np.int64)
    change[rest] = K
    defect = substitute(forms, e[:, None], 25)[:, 0]
    assert not (defect % P).any()
    return reduced_rows(kernel(J.T).T @ np.column_stack((substitute(forms, change, P), defect // P)))[0], K.shape[1]


def test_shared_numerator(a, direction):
    """For the prescribed first digit, eliminate all residue numerators from the two identities."""
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    syzygies, multiples = ordinary_freedom()
    pairs = []
    matrices = []
    for i, coefficients in enumerate(({a: 1}, direction)):
        d, n = {}, [{} for _ in range(6)]
        for index, v in coefficients.items():
            j, m = fields[index-1]
            accumulate(d, algebra.shifted(algebra.gradient[j], m), v)
            accumulate(n[j], {algebra.add(algebra.source, m): v})
        pairs.append((d, n))
        matrices.extend([cross(d, k) for k in syzygies] + ([{} for _ in multiples] if i else multiples))
    (d0, n0), (d1, n1) = pairs
    constant = cross(d0, n0)
    assert all(v % P == 0 for v in constant.values())
    residual = cross(d0, n1)
    accumulate(residual, cross(d1, n0))
    data = algebra.basis_matrix([*matrices, residual])
    base, derivative = np.split(data[:, :-1], 2, axis=1)
    columns = np.column_stack((base, derivative @ kernel(base))) % P
    _, pivots = reduced_rows(np.column_stack((columns, data[:, -1])))
    assert columns.shape[1] in pivots


def verify():
    forms, shear = denominator_model()
    assert line_obstruction(forms, shear[0], shear[4]) == [sp.Symbol('u')]
    assert line_obstruction(forms, shear[1], shear[3]) == [1]
    rows, _ = endpoint(forms, shear[4])
    assert rows[-1, -1] and not rows[-1, :-1].any()
    rows, n = endpoint(forms, shear[3])
    variables = sp.symbols(f'z:{n}')
    terms = [x*y for x, y in combinations_with_replacement(variables, 2)] + [1]
    equations = [sum(int(c)*m for c, m in zip(row, terms) if c) for row in rows]
    assert list(sp.groebner(equations, *variables, modulus=P, order='grevlex')) == [1]

    # q = e_a + sqrt(5*unit)*z + 5*w, with both displayed jets checked before projection.
    jets = [(shear[0], 1, {2: 1}, {11: 2, 13: 2}),
            (shear[2], 2, {5: 2, 10: 2, 17: 1, 24: 1, 31: 1}, {6: 4})]
    for a, unit, direction, correction in jets:
        eye = np.eye(36, dtype=np.int64)
        z = sum(v*eye[i] for i, v in direction.items())
        w = sum(v*eye[i] for i, v in correction.items())
        J = polar_matrices(forms, 36) @ eye[a]
        assert not (J @ z % P).any()
        defect = substitute(forms, eye[a, :, None], 25)[:, 0]
        assert not (defect % P).any()
        assert not ((defect // P + J @ w + unit*substitute(forms, z[:, None], P)[:, 0]) % P).any()
        test_shared_numerator(a, direction)
    print('Exactly the p0 and p2 points admit geometric denominator jets through pi^3 at index two.')
    print('Both displayed first digits fail the ordinary identities for every integral numerator.')


if __name__ == '__main__':
    verify()
