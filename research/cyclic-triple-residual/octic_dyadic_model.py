"""An integral model of the 62 octic quadrics and its geometric special fiber."""
from functools import lru_cache
from itertools import combinations

import numpy as np

from octic_equations import load_lift, monomial_fields, ordinary_blocks, ordinary_equations


def binary_echelon(matrix):
    rows = np.asarray(matrix, dtype=np.int64).copy() % 2
    pivots = []
    for j in range(rows.shape[1]):
        r = len(pivots)
        candidates = np.flatnonzero(rows[r:, j])
        if not len(candidates):
            continue
        k = r + candidates[0]
        rows[[r, k]] = rows[[k, r]]
        active = np.flatnonzero(rows[:, j])
        rows[active[active != r]] ^= rows[r]
        pivots.append(j)
    return rows, pivots


def row_basis(matrix):
    rows, pivots = binary_echelon(matrix)
    return rows[:len(pivots)]


def solve_linear(matrix, rhs):
    n = matrix.shape[1]
    rows, pivots = binary_echelon(np.column_stack((matrix, rhs)))
    if n in pivots:
        return None
    free = sorted(set(range(n)) - set(pivots))
    value = np.zeros(n, dtype=np.int64)
    value[pivots] = rows[:len(pivots), -1]
    kernel = np.zeros((n, len(free)), dtype=np.int64)
    kernel[pivots] = rows[:len(pivots), free]
    kernel[free] = np.eye(len(free), dtype=np.int64)
    return value, kernel


def linear_kernel(matrix):
    return solve_linear(matrix, np.zeros(len(matrix), dtype=np.int64))[1]


def substitute(forms, basis, modulus):
    n, d = basis.shape
    i, j = np.triu_indices(n)
    a, b = np.triu_indices(d)
    matrices = np.zeros((len(forms), n, n), dtype=np.int64)
    matrices[:, i, j] = forms % modulus
    value = basis.T @ matrices @ basis
    return (value[:, a, b] + (a != b) * value[:, b, a]) % modulus


def polar_matrices(forms, n):
    i, j = np.triu_indices(n)
    matrices = np.zeros((len(forms), n, n), dtype=np.int64)
    matrices[:, i, j] = forms
    return matrices + matrices.transpose(0, 2, 1)


def integral_basis(rows, precision, keep, prime=2):
    """Use unit pivots, tracking lost digits when a whole block is divisible by the prime."""
    modulus = prime**precision
    matrix = np.array(rows, dtype=object) % modulus
    for i in range(len(matrix)):
        block = matrix[i:]
        while True:
            residues = np.asarray(block % prime, dtype=np.int64)
            unit_columns = np.flatnonzero(residues.any(axis=0))
            if len(unit_columns):
                break
            assert modulus > prime**keep
            block //= prime
            modulus //= prime
        j = unit_columns[0]
        k = i + np.flatnonzero(residues[:, j])[0]
        matrix[[i, k]] = matrix[[k, i]]
        pivot = matrix[i] * pow(int(matrix[i, j]), -1, modulus) % modulus
        matrix[i] = pivot
        tail = matrix[i + 1:]
        tail[:] = (tail - tail[:, j:j + 1] * pivot) % modulus
    assert modulus >= prime**keep
    return np.asarray(matrix % prime**keep, dtype=np.int64)


def lattice_change():
    """Map the integral-model coordinates to ordinary coordinates, with the special plane ordered first."""
    triples = [(0, 14, 31), (2, 7, 14), (3, 8, 15), (4, 9, 16), (5, 10, 17)]
    basis = np.zeros((36, 5), dtype=np.int64)
    for j, triple in enumerate(triples):
        basis[list(triple), j] = 1
    complement = sorted(set(range(36)) - {t[0] for t in triples})
    change = np.column_stack((basis, 2 * np.eye(36, dtype=np.int64)[:, complement]))
    # Put the four coordinates of the special plane first.
    order = [1, 2, 3, 4, 0, *range(5, 36)]
    return change, order


@lru_cache(maxsize=1)
def integral_model():
    D, N, _ = load_lift()
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    rows, rank = ordinary_equations(ordinary_blocks(fields, D, N))
    assert rank == 1420 and len(rows) == 62
    first = integral_basis(rows, 300, 10)
    change, order = lattice_change()
    second = integral_basis(substitute(first, change, 1024), 10, 8)
    return substitute(second, np.eye(36, dtype=np.int64)[:, order], 256)


def split_quadric(q, n):
    i, j = np.triu_indices(n)
    polar = polar_matrices(q[None, :], n)[0] % 2
    distinct = {r.tobytes(): r for r in polar if np.any(r)}
    if not 2 <= len(distinct) <= 3:
        return None
    v, w = list(distinct.values())[:2]
    if not np.array_equal(polar, (np.outer(v, w) + np.outer(w, v)) % 2):
        return None
    extra = (q[i == j] + v * w) % 2
    if not np.any(extra):
        pair = v, w
    elif np.array_equal(extra, v):
        pair = v, (v + w) % 2
    elif np.array_equal(extra, w):
        pair = w, (v + w) % 2
    else:
        return None
    a, b = pair
    assert np.array_equal(q, (a[i] * b[j] + (i != j) * a[j] * b[i]) % 2)
    return pair


def find_split(rows, n):
    for q in sorted(rows, key=np.count_nonzero):
        pair = split_quadric(q, n)
        if pair is not None:
            return pair
    for i, j in combinations(range(len(rows)), 2):
        pair = split_quadric(rows[i] ^ rows[j], n)
        if pair is not None:
            return pair
    return None


def geometric_cover(forms, n, *, keep=(), nonzero=(), first_order=None, first_order_extra=None):
    """Bound the geometric zero set by binary linear subspaces.

    Optionally require a first-order lift. On x=Bv, every derivative times
    a correction lies in the span of the coefficient vectors of v_i z_j.
    Projecting out these columns gives necessary quadratic equations on v.
    An optional extra quadratic vector may occur with an unknown scalar in
    the lifting equation. Its restricted monomial columns can also be eliminated.
    The returned spaces overbound any terminal nonlinear residual equations.
    """
    allowed = set(keep)
    polar = polar_matrices(forms % 2, n)
    visited = set()
    remaining = []

    def visit(basis):
        basis = row_basis(basis.T).T
        d = basis.shape[1]
        key = (d, np.packbits(basis).tobytes())
        if key in visited:
            return
        visited.add(key)
        active = set(np.flatnonzero(basis.any(axis=1)))
        if not d or active <= allowed or (nonzero and not active.intersection(nonzero)):
            return
        quadrics = substitute(forms, basis, 2)
        if first_order is not None:
            columns = (polar @ basis % 2).reshape(len(forms), -1)
            if first_order_extra is not None:
                columns = np.column_stack((columns, substitute(first_order_extra, basis, 2)))
            rhs = substitute(first_order, basis, 2)
            reduced, pivots = binary_echelon(np.column_stack((columns, rhs)))
            r = sum(i < columns.shape[1] for i in pivots)
            quadrics = np.vstack((quadrics, reduced[r:len(pivots), columns.shape[1]:]))
        quadrics = row_basis(quadrics)
        if len(quadrics):
            a, b = np.triu_indices(d)
            off = np.flatnonzero(a != b)
            diag = np.flatnonzero(a == b)
            reduced, pivots = binary_echelon(quadrics[:, np.r_[off, diag]])
            r = sum(i < len(off) for i in pivots)
            if r < len(pivots):
                linear = reduced[r:len(pivots), len(off):]
                visit(basis @ linear_kernel(linear) % 2)
                return
            pair = find_split(quadrics, d)
            if pair is not None:
                for factor in pair:
                    visit(basis @ linear_kernel(factor[None, :]) % 2)
                return
        remaining.append((basis, quadrics))

    visit(np.eye(n, dtype=np.int64))
    return remaining


def special_plane(forms):
    assert len(row_basis(forms)) == 62
    i, j = np.triu_indices(36)
    assert not np.any(forms[:, j < 4] % 2)
    assert not geometric_cover(forms, 36, keep=range(4))
    return forms[:, j < 4] // 2, forms[:, (i < 4) & (j >= 4)], forms[:, i >= 4]


if __name__ == '__main__':
    special_plane(integral_model())
    print('The reduced geometric special fiber is a projective 3-plane.')
