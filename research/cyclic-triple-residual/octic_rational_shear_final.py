"""Exclude the last rational residue cases in the X1 family over Q_5, including numerator poles."""
from itertools import product

import numpy as np

from octic_equations import accumulate, cross
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, second_digit, substitute
from octic_fermat_shears import project_row
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination, remainder, residue
from octic_source_lift import algebra
from octic_shear_pole_tests import independent_columns, leading_blocks, pole_slice
from octic_unramified_shear_families import affine_space, rational_points


def finite_digits(B, rows):
    """Enumerate affine points, restricting large systems on disjoint single-coordinate slices."""
    n = B.shape[1]
    if n <= 6:
        x = np.array([[1, *v] for v in product(range(P), repeat=n-1)], dtype=np.int64).T
        i, j = np.triu_indices(n)
        valid = ~(rows @ (x[i]*x[j]) % P).any(axis=0)
        yield from (B @ x[:, valid] % P).T
        return
    i, j = np.triu_indices(n)
    weights = np.count_nonzero(rows, axis=0)
    score = np.bincount(i, weights, minlength=n) + np.bincount(j, weights, minlength=n)
    k = 1 + np.argmax(score[1:])
    for value in range(P):
        change = np.delete(np.eye(n, dtype=np.int64), k, axis=1)
        change[k, 0] = value
        space = affine_space(B @ change % P, substitute(rows, change, P))
        if space is not None:
            yield from finite_digits(*space)


def third_digit_data(polar, point):
    a = np.flatnonzero(point)[0]
    keep = np.arange(36) != a
    J = (polar @ point)[:, keep]
    rows, pivots = reduced_rows(np.column_stack((J, np.eye(len(J), dtype=np.int64))))
    active = [j for j in pivots if j < 35]
    solver = np.zeros((36, len(J)), dtype=np.int64)
    solver[np.flatnonzero(keep)[active]] = rows[:len(active), 35:]
    K = np.zeros((36, 35-len(active)), dtype=np.int64)
    K[keep] = kernel(J)
    return solver, K, kernel(J.T).T


def third_digit(forms, polar, point, w, data):
    """Solve the linear equation on the next correction modulo 25 to test Q through 625."""
    solver, K, left = data
    center = point + P*w
    val = substitute(forms, center[:, None], P**4)[:, 0]
    assert not (val % P**2).any()
    rhs = -(val // P**2)
    v = solver @ rhs % P
    J = polar @ center
    rem = rhs - J @ v
    assert not (rem % P).any() and not (J @ K % P).any()
    U = left @ (J @ K // P) % P
    rows, pivots = reduced_rows(np.column_stack((U, left @ (rem // P))))
    if U.shape[1] in pivots:
        return None
    s = np.zeros(U.shape[1], dtype=np.int64)
    s[pivots] = rows[:, -1]
    return np.column_stack(((v + K @ s) % P, K @ kernel(U) % P))


def fraction_field_test(ds, ns, syzygies, multiples, point, w, T, first_pivots, K,
                        *, target_divisor=P, expected_nullity=1):
    q = point + P*w
    d, n = linear_combination(ds, q), field_sum(ns, q)
    cols = [cross(d, f) for f in syzygies] + multiples
    residual = cross(d, n)
    keys = sorted(set().union(*cols, residual))
    matrix = algebra.basis_matrix([*cols, residual])
    A, r = matrix[:, :-1], matrix[:, -1]
    assert not (r % target_divisor).any() and not (A @ K % P).any()
    first = np.column_stack((A[:, first_pivots], A @ K // P))
    dependency = kernel(first)
    nullity = dependency.shape[1]
    if expected_nullity is not None:
        assert nullity == expected_nullity
    base = {}
    for c in (np.column_stack((first, r//target_divisor)) % P).T:
        project_row({keys[i]: int(c[i]) for i in np.flatnonzero(c)}, base)
    assert len(base) == 379-nullity
    # With the target already increasing rank by one, the divided columns must
    # have a nonzero projective dependence in the quotient by that augmented span.
    for u in rational_points(nullity):
        b = dependency @ u % P
        numerator = field_sum(syzygies, (K @ b[len(first_pivots):] % P)[:len(syzygies)])
        carry = first @ b
        assert not (carry % P).any()
        constant = {keys[i]: int(carry[i]//P % P) for i in np.flatnonzero(carry//P % P)}
        values = []
        for j, v in enumerate(T.T):
            c = cross(linear_combination(ds, v), numerator)
            if j == 0:
                accumulate(c, constant)
            values.append(remainder(c, base))
        # With an empty quotient every third digit satisfies this direction.
        if not any(values):
            return True
        result = algebra.basis_matrix(values)
        if kernel(result)[0].any():
            return True
    return False


def verify():
    forms, _ = denominator_model(keep=4)
    ds, ns = integral_pairs()
    S, F = independent_columns()
    polar = polar_matrices(forms, 36)
    E = np.eye(36, dtype=np.int64)
    points = [E[7]+t*E[8] for t in range(5)] + [E[8]+t*E[10] for t in range(5)]
    points += [E[7]+E[8]+E[9], E[7]+4*E[8]+2*E[9], E[8]+4*E[9], E[9], E[10]]
    totals = {}
    for q in points:
        changes, quadrics = affine_space(*second_digit(forms, q))
        blocks = leading_blocks(ds, S, F, q, changes)
        digits = set()
        for u in rational_points(len(blocks[0])):
            space = pole_slice(blocks, u, changes, quadrics)
            if space is not None:
                digits.update(tuple(int(x) for x in w) for w in finite_digits(*space))
        data = third_digit_data(polar, q)
        base_d = linear_combination(ds, q)
        cols = [cross(base_d, f) for f in S] + F
        A = algebra.basis_matrix(cols)
        _, first_pivots = reduced_rows(A)
        K = kernel(A)
        count = passed = 0
        for w in digits:
            w = np.array(w, dtype=np.int64)
            T = third_digit(forms, polar, q, w, data)
            if T is not None:
                count += 1
                passed += bool(fraction_field_test(ds, ns, S, F, q, w, T, first_pivots, K))
        totals[tuple(q)] = count, passed
        print(f'{q[6:11].tolist()}: {len(digits)} first corrections, {count} through 625, {passed} after rank test.', flush=True)
    assert {k: v for k, v in totals.items() if v[0]} == {tuple(E[7]): (25, 0), tuple(E[9]): (125, 0)}


if __name__ == '__main__':
    verify()
