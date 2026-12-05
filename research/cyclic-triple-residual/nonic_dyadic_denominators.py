"""Prove that the 28 ordinary denominator quadrics have no projective Q_2-point."""
from math import gcd

import numpy as np

from nonic_common_field import coefficient_system
from nonic_global_base_quadrics import check_factored_rows
from nonic_varying_cubic_obstruction import rational_quadrics


def binary_echelon(matrix):
    rows = np.array(matrix, dtype=np.uint8, copy=True) % 2
    pivots = []
    for col in range(rows.shape[1]):
        i = len(pivots)
        choices = np.flatnonzero(rows[i:, col])
        if not len(choices):
            continue
        rows[[i, i+choices[0]]] = rows[[i+choices[0], i]]
        active = np.flatnonzero(rows[:, col])
        rows[active[active != i]] ^= rows[i]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def primitive_basis(rows):
    """Integral rational row operations give independent reductions modulo two."""
    pivots = {}
    for original in rows:
        row = list(original)
        while True:
            mask = sum((v % 2) << i for i, v in enumerate(row))
            if not mask:
                content = gcd(*row)
                assert content > 1
                row = [v//content for v in row]
                continue
            pivot = (mask & -mask).bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row = [v-w for v, w in zip(row, pivots[pivot])]
    return list(pivots.values())


def transform_quadrics(rows, change):
    # Use Python integers throughout. Only the final enumeration works modulo two.
    n, k = change.shape
    i, j = np.triu_indices(n)
    upper = np.zeros((len(rows), n, n), dtype=object)
    upper[:, i, j] = rows
    change = change.astype(object)
    transformed = change.T @ upper @ change
    a, b = np.triu_indices(k)
    return np.where(a == b, transformed[:, a, b],
                    transformed[:, a, b]+transformed[:, b, a]).tolist()


def packed_residues(rows, n):
    """Enumerate all nonzero F_2-vectors satisfying the quadrics, 32 equations per word."""
    assert len(rows) <= 32 and n <= 30
    i, j = np.triu_indices(n)
    coefficients = np.zeros(len(i), dtype=np.uint32)
    for index, row in enumerate(rows):
        coefficients |= np.array([v % 2 for v in row], dtype=np.uint32) << index
    table = np.zeros((n, n), dtype=np.uint32)
    table[i, j] = table[j, i] = coefficients

    def linear_values(entries):
        values = np.zeros(1 << len(entries), dtype=np.uint32)
        for index, entry in enumerate(entries):
            size = 1 << index
            values[size:2*size] = values[:size] ^ entry
        return values

    def quadratic_values(indices):
        values = np.zeros(1 << len(indices), dtype=np.uint32)
        for index, axis in enumerate(indices):
            size = 1 << index
            cross = linear_values(table[axis, indices[:index]])
            values[size:2*size] = values[:size] ^ table[axis, axis] ^ cross
        return values

    k = n//2
    left, right = np.arange(k), np.arange(k, n)
    values = quadratic_values(left)
    high = quadratic_values(right)
    shifts = [linear_values(table[axis, left]) for axis in right]
    roots = []
    for step in range(len(high)):
        gray = step ^ (step >> 1)
        if step:
            # Exactly one bit in the right half changes.
            changed = (step & -step).bit_length()-1
            values ^= shifts[changed]
        low = np.flatnonzero(values == high[gray]).astype(np.uint32)
        if len(low):
            roots.append((np.uint32(gray) << k) | low)
    roots = np.sort(np.concatenate(roots))
    assert roots[0] == 0
    return roots[1:]


def primitive_residues(roots, original):
    n = original.shape[1]
    pieces = []
    for start in range(0, len(roots), 32768):
        block = roots[start:start+32768]
        vectors = ((block[:, None] >> np.arange(n)) & 1).astype(np.uint8)
        image = vectors @ original.T % 2
        pieces.append(vectors[image.any(axis=1)])
    return np.vstack(pieces) if pieces else np.empty((0, n), dtype=np.uint8)


def integral_lattice(span, pivots):
    """Parametrize exactly the integer vectors whose residues belong to span."""
    n, rank = span.shape
    complement = [i for i in range(n) if i not in pivots]
    assert np.array_equal(span[pivots], np.eye(rank, dtype=np.uint8))
    return np.column_stack((span, 2*np.eye(n, dtype=np.int64)[:, complement]))


def dyadic_test(rows):
    n = 28
    total = np.eye(n, dtype=np.int64)
    for step, (raw_count, primitive_count, rank) in enumerate(
            [(1535, 1535, 11), (6143, 6128, 15), (2559, 0, 0)]):
        basis = primitive_basis(rows)
        roots = packed_residues(basis, n)
        relevant = primitive_residues(roots, (total % 2).astype(np.uint8))
        span, pivots = binary_echelon(relevant)
        assert (len(roots), len(relevant), len(pivots)) == (raw_count, primitive_count, rank)
        print(f'Model {step}: {len(roots)} nonzero residues, {len(relevant)} '
              f'primitive in original coordinates, span {len(pivots)}.', flush=True)
        if not len(relevant):
            return
        change = integral_lattice(span.T, pivots)
        total = total @ change
        rows = transform_quadrics(basis, change)
    raise AssertionError('A residue with primitive original coordinates survived')


if __name__ == '__main__':
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    equations = third+fourth
    check_factored_rows(equations)
    assert (len(equations), n) == (1842, 28)
    dyadic_test(rational_quadrics(equations, n, (6468, 1813, 28)))
