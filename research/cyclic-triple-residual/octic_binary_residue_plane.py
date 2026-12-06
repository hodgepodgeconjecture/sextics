"""Exclude every rational five-adic lift above the binary quadratic residue plane."""
from collections import Counter
from itertools import islice

import numpy as np

from octic_equations import cross
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, second_digit
from octic_rational_shear_final import finite_digits, fraction_field_test, third_digit, third_digit_data
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination
from octic_shear_pole_tests import independent_columns, leading_blocks, pole_slice
from octic_source_lift import algebra
from octic_unramified_shear_families import affine_space, rational_points


def affine_kernel(rows):
    """Parametrize the kernel on the chart where its first coordinate is one."""
    basis = kernel(rows)
    pivots = np.flatnonzero(basis[0])
    if not len(pivots):
        return None
    j = pivots[0]
    v = basis[:, j] * pow(int(basis[0, j]), -1, P) % P
    free = np.delete(basis, j, axis=1)
    return np.column_stack((v, (free - v[:, None]*free[0]) % P))


def coordinate_constraints(tensor):
    """Eliminate all nonconstant coordinates on the first side of a bilinear system."""
    m, n, k = tensor.shape
    rows, pivots = reduced_rows(np.column_stack((tensor[:, 1:].reshape(m, -1), tensor[:, 0])))
    start = sum(j < (n-1)*k for j in pivots)
    return rows[start:, -k:]


def pure_power_directions(blocks):
    """Prove two digit slices cover all possible leading vectors at the pure eighth power."""
    size = len(blocks[0])
    tensor = algebra.basis_matrix([c for row in blocks for c in row]).reshape(-1, len(blocks), size) % P
    directions = np.eye(size, dtype=np.int64)
    assert size == 9
    selected = directions[[3, 5]]
    slices = [tensor @ v % P for v in selected]
    charts = Counter()

    def cover(U, W):
        # Both coordinates use an affine chart. U maps into leading numerator
        # space, W into first-digit parameter space (including the constant).
        while not any(not (rows @ W % P).any() for rows in slices):
            restricted = W.T @ tensor @ U % P
            for side, equations in enumerate((restricted.transpose(0, 2, 1), restricted)):
                rows = coordinate_constraints(equations)
                if len(rows):
                    change = affine_kernel(rows)
                    if change is None:
                        charts['empty'] += 1
                        return
                    if side == 0:
                        W = W @ change % P
                    else:
                        U = U @ change % P
                    break
            else:
                assert U.shape[1] > 1, 'Found a possible leading vector outside both slices'
                for digit in range(P):
                    part = U[:, 1:].copy()
                    part[:, 0] = (U[:, 0] + digit*U[:, 1]) % P
                    cover(part, W)
                return
        charts['covered'] += 1

    for i in range(size):
        cover(directions[:, i:], np.eye(len(blocks), dtype=np.int64))
    assert charts == {'covered': 39, 'empty': 2}
    return selected


def small_product(A, B):
    """Use BLAS for integer products with an explicit exact binary64 bound."""
    assert A.shape[-1]*int(np.abs(A).max())*int(np.abs(B).max()) < 2**53
    return (A.astype(np.float64) @ B.astype(np.float64)).astype(np.int64)


class NextDigit:
    """Batch the linear solvability test for the denominator modulo 625."""
    def __init__(self, forms, polar, point):
        self.forms = forms % P**4
        self.point = point
        self.data = third_digit_data(polar, point)
        self.solve, K, L = self.data
        J = polar @ point
        self.left = L
        self.constant = L @ (J @ K // P) % P
        self.divided = L @ J // P % P
        self.projected = (L @ polar.reshape(len(J), -1)).reshape(len(L), 36, 36) % P
        self.slopes = (self.projected.transpose(2, 0, 1) @ K % P).reshape(36, -1)
        self.i, self.j = np.triu_indices(36)

    def passing(self, digits):
        W = np.asarray(digits, dtype=np.int64)
        center = self.point + P*W
        defect = small_product(center[:, self.i]*center[:, self.j], self.forms.T) % P**4
        assert not (defect % P**2).any()
        rhs = -(defect // P**2)
        v = rhs @ self.solve.T % P
        lifted = rhs @ self.left.T
        assert not (lifted % P).any()
        slopes = self.projected.transpose(1, 0, 2).reshape(36, -1)
        polar_term = small_product(v, slopes).reshape(len(v), len(self.left), 36)
        h = (lifted // P - v @ self.divided.T - (W[:, None, :]*polar_term).sum(axis=2)) % P
        U = (small_product(W, self.slopes).reshape(len(W), *self.constant.shape) + self.constant) % P
        ids = np.flatnonzero(~((~U.any(axis=2)) & (h != 0)).any(axis=1))
        if not len(ids):
            return []
        matrices, inverse = np.unique(U[ids].astype(np.uint8).reshape(len(ids), -1), axis=0, return_inverse=True)
        passing = []
        for i, matrix in enumerate(matrices):
            group = ids[inverse == i]
            left = kernel(matrix.reshape(self.constant.shape).T.astype(np.int64))
            passing.extend(W[group[~(h[group] @ left % P).any(axis=1)]])
        return passing


def verify():
    forms, _ = denominator_model(keep=4)
    polar = polar_matrices(forms, 36)
    ds, ns = integral_pairs()
    syzygies, multiples = independent_columns()
    census = {}
    for coords in rational_points(3):
        p = np.zeros(36, dtype=np.int64)
        p[20:23] = coords
        d = linear_combination(ds, p)
        target = cross(d, field_sum(ns, p))
        cols = [cross(d, f) for f in syzygies] + multiples
        _, pivots = reduced_rows(algebra.basis_matrix([*cols, target]))
        assert pivots[-1] == len(cols)  # Integral numerator impossible.
        D, R = affine_space(*second_digit(forms, p))
        blocks = leading_blocks(ds, syzygies, multiples, p, D, residual=target)
        directions = (pure_power_directions(blocks) if coords == [0, 0, 1]
                      else rational_points(len(blocks[0])))
        checker = NextDigit(forms, polar, p)
        seen, possible = set(), []
        for u in directions:
            space = pole_slice(blocks, u, D, R)
            if space is None:
                continue
            digits = finite_digits(*space)
            while batch := list(islice(digits, 512)):
                fresh = []
                for digit in batch:
                    key = digit.astype(np.uint8).tobytes()
                    if key not in seen:
                        fresh.append(digit)
                        seen.add(key)
                if fresh:
                    possible.extend(checker.passing(fresh))
        census[tuple(coords)] = (len(seen), len(possible))
        print(coords, len(seen), len(possible), flush=True)
        if possible:
            assert coords == [0, 1, 0] and len(possible) == 125
            A = algebra.basis_matrix(cols)
            K = kernel(A)
            for w in possible:
                space = third_digit(forms, polar, p, w, checker.data)
                assert space is not None
                assert not fraction_field_test(ds, ns, syzygies, multiples, p, w, space, pivots[:-1], K,
                                               target_divisor=1, expected_nullity=None)
    counts = {p: v for p, v in census.items() if v != (0, 0)}
    assert len(census) == 31 and counts == {
        (1, 1, 0): (1125, 0), (1, 2, 0): (1125, 0), (1, 3, 0): (1625, 0),
        (1, 4, 0): (625, 0), (1, 0, 0): (32625, 0), (0, 1, 0): (476525, 125),
        (0, 0, 1): (3225, 0)}
    print('All 31 binary quadratic residue points excluded over Q5.')


if __name__ == '__main__':
    verify()
