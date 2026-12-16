"""Dyadic weighted initial rows for the finite five-component section."""
from heapq import heappop, heappush
from itertools import combinations_with_replacement, product
from math import gcd, prod

import numpy as np

from octic_dyadic_model import integral_basis, lattice_change, substitute

PAIRS = list(combinations_with_replacement(range(34), 2))
TRIPLES = list(combinations_with_replacement(range(34), 3))
PRECISION = 14


def chart():
    change, order = lattice_change()
    change = change[:, order]
    killed = []
    for index in (1, 3):
        column, = np.flatnonzero(change[index])
        killed.append(column)
    assert killed == [5, 1]
    return np.delete(np.delete(change, killed, axis=1), [1, 3], axis=0)


def coefficient_planes(rows, precision):
    return [[int.from_bytes(np.packbits((row >> bit) & 1, bitorder='little'), 'little')
             for bit in range(precision)] for row in rows]


def weighted_pivots(rows, weights, scale):
    """Row additions in the unscaled coefficients, with v(2) measured as scale."""
    digits = len(rows[0])
    layers = {}
    for weight in np.unique(weights):
        mask = int.from_bytes(np.packbits(weights == weight, bitorder='little'), 'little')
        for bit in range(digits):
            layers.setdefault(weight + bit*scale, []).append((bit, mask))
    # All variable weights are nonnegative. Unknown coefficient digits have
    # total weight at least digits*scale in every column.
    layers = [(w, layers[w]) for w in sorted(layers) if w < digits*scale]

    def enqueue(row, index, start):
        for layer in range(start, len(layers)):
            initial = 0
            for bit, mask in layers[layer][1]:
                initial |= row[bit] & mask
            if initial:
                heappush(pending, (layer, index, initial, row))
                return

    pending, pivots = [], {}
    for index, row in enumerate(rows):
        enqueue(list(row), index, 0)
    while pending:
        layer, index, initial, row = heappop(pending)
        weight = layers[layer][0]
        column = initial.bit_length() - 1
        if column not in pivots:
            pivots[column] = row, weight
            yield initial, row, weight
            continue
        other, old_weight = pivots[column]
        shift, remainder = divmod(weight - old_weight, scale)
        assert shift >= 0 and remainder == 0
        carry = 0
        for bit in range(shift, digits):
            left, right = row[bit], other[bit-shift]
            row[bit] = left ^ right ^ carry
            carry = (left & right) | ((left ^ right) & carry)
        enqueue(row, index, layer)


def weighted_initials(rows, weights, scale):
    for initial, _, _ in weighted_pivots(rows, weights, scale):
        yield initial


def denominator_rows(section, basis):
    # The exported forms are affine. Reinsert the scale q2-q5, so no
    # assumption about it being a dyadic unit is needed.
    free = section['free_parameter_indices']
    assert free == [i for i in range(36) if i not in (1, 2, 3)]
    assert section['gauge'] == 'q1=q3=0, q2=1+q5'
    index = {q: i+1 for i, q in enumerate(free)}
    old = [i for i in range(36) if i not in (1, 3)]
    affine_basis = np.vstack((basis[old.index(2)]-basis[old.index(5)],
                              basis[[old.index(i) for i in free]]))
    assert np.array_equal(affine_basis[0], np.eye(34, dtype=int)[0]-np.eye(34, dtype=int)[2])
    def homogenize(row, degree):
        return {(0,)*(degree-len(m)) + tuple(index[i] for i in m): c for m, c in row}

    quadrics = [homogenize(row, 2) for row in section['quadrics']]
    quadrics = integral_basis([[row.get(m, 0) for m in PAIRS] for row in quadrics], 500, 40)
    quadrics = integral_basis(substitute(quadrics, affine_basis, 2**40), 40, PRECISION)
    assert quadrics.shape == (63, 595)

    cubic = homogenize(section['shared_numerator_cubic'], 3)
    positions = {m: i for i, m in enumerate(TRIPLES)}
    exact = [0]*len(TRIPLES)
    for m, coeff in cubic.items():
        for image in product(*(np.flatnonzero(affine_basis[i]) for i in m)):
            factor = prod(int(affine_basis[i, j]) for i, j in zip(m, image))
            exact[positions[tuple(sorted(image))]] += coeff * factor
    content = gcd(*exact)
    assert content
    modulus = 2**PRECISION
    cubics = coefficient_planes([np.array([(v//content) % modulus for v in exact])], PRECISION)
    for i in range(34):
        columns = [positions[tuple(sorted((*m, i)))] for m in PAIRS]
        block = np.zeros((len(quadrics), len(TRIPLES)), dtype=np.int64)
        block[:, columns] = quadrics
        cubics.extend(coefficient_planes(block, PRECISION))
    return coefficient_planes(quadrics, PRECISION), cubics
