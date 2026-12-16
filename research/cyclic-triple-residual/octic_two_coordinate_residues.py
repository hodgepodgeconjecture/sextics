"""Bound Q5 reductions in the whole 36-coordinate invariant system with at most two nonzero entries."""
from itertools import combinations, combinations_with_replacement, product

import numpy as np

from octic_equations import cross
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, second_digit
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination
from octic_rational_shear_final import finite_digits, fraction_field_test, third_digit, third_digit_data
from octic_shear_pole_tests import independent_columns, leading_blocks, pole_slice
from octic_source_lift import algebra
from octic_unramified_shear_families import affine_space, families, rational_points


def verify():
    forms, _ = denominator_model(keep=4)
    ds, ns = integral_pairs()
    syzygies, multiples = independent_columns()
    annihilators = [kernel(B.T).T for _, B in families()]
    polar = polar_matrices(forms, 36)
    positions = {m: j for j, m in enumerate(combinations_with_replacement(range(36), 2))}
    examined = through_25 = through_filter = 0
    remaining = set()
    for size in (1, 2):
        x = np.array([[1, *tail] for tail in product(range(1, P), repeat=size-1)], dtype=np.int64).T
        i, j = np.triu_indices(size)
        for support in combinations(range(36), size):
            examined += x.shape[1]
            where = [positions[support[k], support[l]] for k, l in zip(i, j)]
            values = forms[:, where] @ (x[i]*x[j])
            for col in np.flatnonzero(~(values % P).any(axis=0)):
                point = np.zeros(36, dtype=np.int64)
                point[list(support)] = x[:, col]
                if any(not (A @ point % P).any() for A in annihilators):
                    continue
                J = polar @ point
                if (kernel(J.T).T @ (values[:, col] // P) % P).any():
                    continue
                through_25 += 1
                d, n = linear_combination(ds, point), field_sum(ns, point)
                residual = cross(d, n)
                cols = [cross(d, s) for s in syzygies] + multiples
                assert len(cols) in reduced_rows(algebra.basis_matrix([*cols, residual]))[1]
                space = affine_space(*second_digit(forms, point))
                if space is None:
                    continue
                through_filter += 1
                changes, _ = space
                blocks = leading_blocks(ds, syzygies, multiples, point, changes, residual=residual)
                if support == (20, 24):
                    assert len(blocks[0]) == 1
                    digit_space = pole_slice(blocks, [1], changes, space[1])
                    assert digit_space is not None
                    data = third_digit_data(polar, point)
                    corrections = list(finite_digits(*digit_space))
                    assert len(corrections) == 125
                    assert all(third_digit(forms, polar, point, w, data) is None for w in corrections)
                    continue
                if support == (24,):
                    corrections = set()
                    assert len(blocks[0]) == 2
                    for u in rational_points(2):
                        digit_space = pole_slice(blocks, u, changes, space[1])
                        if digit_space is not None:
                            corrections.update(tuple(w) for w in finite_digits(*digit_space))
                    assert len(corrections) == 125
                    data = third_digit_data(polar, point)
                    A = algebra.basis_matrix(cols)
                    _, pivots = reduced_rows(A)
                    K = kernel(A)
                    for correction in corrections:
                        w = np.array(correction)
                        T = third_digit(forms, polar, point, w, data)
                        assert T is not None
                        assert not fraction_field_test(ds, ns, syzygies, multiples, point, w, T, pivots, K,
                                                       target_divisor=1, expected_nullity=None)
                    continue
                if blocks:
                    remaining.add(tuple((i, int(point[i])) for i in support))
    expected = {((i, 1),) for i in (20, 21, 22)}
    for i, j in ((20, 21), (20, 22), (21, 22)):
        expected.update(((i, 1), (j, a)) for a in range(1, P))
    assert (examined, through_25, through_filter) == (2556, 53, 36)
    assert remaining == expected
    print('2,556 projective residues tested; 15 possible reductions, all requiring numerator poles.')


if __name__ == '__main__':
    verify()
