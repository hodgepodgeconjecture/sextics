"""Exact polynomial row operations for the three-factor denominator calculation."""
from itertools import combinations_with_replacement, product

import numpy as np

from nonic_dyadic_denominators import binary_echelon


def monomials(n, degree):
    return list(combinations_with_replacement(range(n), degree))


def bitmask(row):
    return int.from_bytes(np.packbits(row, bitorder='little').tobytes(), 'little')


def integer_products(quadrics, n, degree, precision):
    """Pack each coefficient bit separately, so many integers can be added in parallel."""
    terms = monomials(n, degree)
    positions = {term: i for i, term in enumerate(terms)}
    pairs = monomials(n, 2)
    dtype = np.min_scalar_type((1 << precision)-1)
    values = np.array([[c % (1 << precision) for c in row] for row in quadrics], dtype=dtype)
    rows = []
    for multiplier in monomials(n, degree-2):
        indices = [positions[tuple(sorted(multiplier + pair))] for pair in pairs]
        product_rows = np.zeros((len(values), len(terms)), dtype=dtype)
        product_rows[:, indices] = values
        for row in product_rows:
            rows.append(tuple(bitmask((row >> j) & 1) for j in range(precision)))
    return rows, len(terms)


def divided_span(rows, expected, keep_mod_four=False, *, lift_bits=None):
    """Reduce modulo 2 and divide integral dependencies by 2, preserving their provenance."""
    if lift_bits is None and keep_mod_four:
        lift_bits = 2
    pivots = {}
    previous = []
    lifts = []
    for level, rank in enumerate(expected):
        sources = previous + rows
        dependencies = []
        for j, row in enumerate(rows, len(previous)):
            coeffs, combination = row[0], 1 << j
            while coeffs:
                pivot = coeffs.bit_length()-1
                if pivot not in pivots:
                    pivots[pivot] = coeffs, combination
                    if lift_bits is not None:
                        assert len(row) >= lift_bits
                        lifts.append(row[:lift_bits])
                    break
                other, used = pivots[pivot]
                coeffs ^= other
                combination ^= used
            else:
                dependencies.append(combination)
        assert len(pivots) == rank
        if level+1 == len(expected):
            return lifts if lift_bits is not None else [row for row, _ in pivots.values()]
        precision = len(rows[0])
        rows = []
        for combination in dependencies:
            total = [0]*precision
            while combination:
                lowest = combination & -combination
                summand = sources[lowest.bit_length()-1]
                combination ^= lowest
                carry = 0
                for j in range(precision):
                    a, b = total[j], summand[j]
                    total[j] = a ^ b ^ carry
                    carry = (a & b) | ((a ^ b) & carry)
            assert total[0] == 0
            if any(total[1:]):
                rows.append(tuple(total[1:]))
        previous = [row[:precision-1] for row in sources]
    raise AssertionError('Empty rank schedule')


def restriction(change, degree):
    """Monomial substitution matrix over F_2 for the given column parametrization."""
    n, k = change.shape
    source, target = monomials(n, degree), monomials(k, degree)
    positions = {term: i for i, term in enumerate(target)}
    active = [np.flatnonzero(row) for row in change]
    matrix = np.zeros((len(source), len(target)), dtype=np.uint8)
    for i, term in enumerate(source):
        for indices in product(*(active[j] for j in term)):
            matrix[i, positions[tuple(sorted(indices))]] ^= 1
    return matrix


def projected_consequences(quadrics, change, degree, ranks):
    rows, width = integer_products(quadrics, change.shape[0], degree, 3)
    basis = divided_span(rows, ranks)
    packed = b''.join(row.to_bytes((width+7)//8, 'little') for row in basis)
    binary = np.unpackbits(np.frombuffer(packed, dtype=np.uint8).reshape(len(basis), -1),
                           axis=1, bitorder='little')[:, :width]
    matrix = restriction(change, degree)
    values = np.zeros((len(basis), matrix.shape[1]), dtype=np.uint8)
    for j in range(matrix.shape[1]):
        values[:, j] = binary[:, matrix[:, j] != 0].sum(axis=1) % 2
    return binary_echelon(values)[0]


def full_degree(generators, n, degree):
    """Check that all homogeneous monomials in the indicated degree belong to the ideal."""
    terms = monomials(n, degree)
    positions = {m: i for i, m in enumerate(terms)}
    pivots = {}
    for order, rows in generators:
        masks = [np.flatnonzero(row) for row in rows]
        source = monomials(n, order)
        for multiplier in monomials(n, degree-order):
            columns = [1 << positions[tuple(sorted(multiplier+t))] for t in source]
            for mask in masks:
                bits = sum(columns[i] for i in mask)
                while bits:
                    pivot = bits.bit_length()-1
                    if pivot not in pivots:
                        pivots[pivot] = bits
                        break
                    bits ^= pivots[pivot]
                if len(pivots) == len(terms):
                    return len(terms)
    raise AssertionError(f'Rank {len(pivots)} below {len(terms)}')


def evaluate_f4(points, rows, n, degree):
    multiplication = np.array([[0,0,0,0], [0,1,2,3], [0,2,3,1], [0,3,1,2]], dtype=np.uint8)
    indices = np.array(monomials(n, degree))
    values = np.ones((len(points), len(indices)), dtype=np.uint8)
    for column in indices.T:
        values = multiplication[values, points[:, column]]
    return ((values % 2) @ rows.T % 2) + 2*((values // 2) @ rows.T % 2)


def residue_points(generators, change):
    """Enumerate normalized projective F_4 points, retaining the two binary components separately."""
    n = change.shape[1]
    quadrics = generators[0][1]
    vectors = ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1).astype(np.uint8)
    i, j = np.triu_indices(n)
    signatures = ((vectors[:, i]*vectors[:, j]) @ quadrics.T % 2) @ (1 << np.arange(len(quadrics)))
    indices = np.arange(len(vectors))
    out = set()
    for a in indices:
        # For p=a+w*b, Q(p)=0 iff Q(a)=Q(b)=Q(a+b), since w^2=w+1.
        bs = indices[(signatures == signatures[a]) & (signatures[indices ^ a] == signatures[a])]
        points = vectors[a] + 2*vectors[bs]
        points = points[points.any(axis=1)]
        points = points[points[np.arange(len(points)), np.argmax(points != 0, axis=1)] == 1]
        for d, rows in generators[1:]:
            if len(points):
                points = points[~evaluate_f4(points, rows, n, d).any(axis=1)]
        lifts = (points % 2 @ change.T % 2) + 2*((points // 2) @ change.T % 2)
        multiples = ((0,0,0,0), (0,1,2,3), (0,3,1,2), (0,2,3,1))
        for row in lifts:
            scale = multiples[row[np.flatnonzero(row)[0]]]
            out.add(tuple(scale[v] for v in row))
    return out
