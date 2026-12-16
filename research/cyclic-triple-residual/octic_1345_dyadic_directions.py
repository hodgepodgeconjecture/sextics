"""Restrict the first dyadic motion of a support-1345 denominator on t != 0."""
from itertools import combinations_with_replacement

import numpy as np

from octic_component_support import independent_equations, independent_rows, integral_basis
from octic_dyadic_model import binary_echelon, geometric_cover, row_basis, substitute
from octic_shared_cubic import verify as verify_shared
from octic_source_lift import algebra


def chart_basis(fields):
    n = len(fields) + 1
    center = np.zeros((n, 4), dtype=np.int64)
    quadratics = [m for m in algebra.monomials(2) if algebra.weight(m) == (0, 0, 0)]
    for j, m in enumerate(quadratics):
        for i in (3, 4, 5):
            center[1+fields.index((i, algebra.add(m, algebra.units[i]))), j] = 1
    assert quadratics[-1] == (0, 2, 0, 0, 0, 0)
    _, pivots = binary_echelon(center.T)
    rest = [i for i in range(n) if i not in pivots]
    W = np.column_stack((center, 2*np.eye(n, dtype=np.int64)[:, rest]))
    assert n == 31 and len(rest) == 27
    return W


def chart(*, nonzero_t=True):
    if nonzero_t:
        fields, _, extra = verify_shared()
        rows = independent_rows(fields, 103)
    else:
        fields, rows = independent_equations((1, 3, 4, 5))
    n = len(fields)+1
    pairs = list(combinations_with_replacement(range(n), 2))
    if nonzero_t:
        polynomial = dict(extra)
        rows.append([polynomial.get(m, 0) for m in pairs])
    W = chart_basis(fields)
    model = integral_basis(rows, 300, 30)
    model = integral_basis(substitute(model, W, 2**30), 30, 24)
    assert not geometric_cover(model, n, keep=range(4))
    return model, W, (np.array(pairs) >= 4).sum(axis=1)


def weighted_rows(forms, degrees, numerator, denominator):
    """Row operations on unscaled quadrics, ordered by v2(coeff)+h*normal_degree."""
    precision = 24
    modulus = 1 << precision
    M = forms.copy() % modulus
    for step in range(len(M)):
        block = M[step:]
        low_bit = block & -block
        valuations = np.frexp(low_bit)[1]-1
        valuations[low_bit == 0] = precision
        weights = denominator*valuations + numerator*degrees
        r, col = np.unravel_index(np.argmin(weights), weights.shape)
        minimum = weights[r, col]
        assert minimum < denominator*precision
        M[[step, step+r]] = M[[step+r, step]]
        yield M[step].copy(), int(minimum)
        pivot = int(M[step, col])
        power = pivot & -pivot
        tail = M[step+1:]
        assert not (tail[:, col] % power).any()
        factor = tail[:, col]//power * pow(pivot//power, -1, modulus) % modulus
        tail[:] = (tail-factor[:, None]*M[step]) % modulus
        assert not tail[:, col].any()



def digits(forms, degrees, a, b, count):
    # rho**b = 2. A coefficient with binary digit v and normal degree j
    # enters layer b*v+a*j-minimum after weighting and dividing the row.
    rows = []
    for row, minimum in weighted_rows(forms, degrees, a, b):
        planes = np.zeros((count, len(row)), dtype=np.uint8)
        for layer in range(count):
            powers = minimum+layer-a*degrees
            keep = (powers >= 0) & (powers % b == 0)
            assert np.max(powers[keep]//b, initial=0) < 24
            planes[layer, keep] = (row[keep] >> (powers[keep]//b)) & 1
        rows.append(planes)
    return np.asarray(rows)


def multiple_pivot_layers(model, degrees, a, b, degree, precision):
    n = 31
    pairs = list(combinations_with_replacement(range(n), 2))
    indices = {m: i for i, m in enumerate(combinations_with_replacement(range(n), degree))}
    coefficients = digits(model, degrees, a, b, precision)
    pivots = {}
    pending = []

    def insert(row):
        while row[0]:
            pivot = row[0].bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = row
                return
            other = pivots[pivot]
            carry = [0]*b
            for i, x in enumerate(row):
                y, z = other[i], carry[i % b]
                row[i] = x ^ y ^ z
                carry[i % b] = (x & y) | ((x ^ y) & z)
        # The entire row is divisible by rho, including over a ramified extension.
        if any(row[1:]):
            pending.append(row[1:])

    for monomial in combinations_with_replacement(range(n), degree-2):
        cols = [indices[tuple(sorted(monomial+m))] for m in pairs]
        lifted = np.zeros((len(model), precision, len(indices)), dtype=np.uint8)
        lifted[:, :, cols] = coefficients
        for row in np.packbits(lifted, axis=2, bitorder='little'):
            insert([int.from_bytes(layer, 'little') for layer in row])
    while pending:
        work, pending = pending, []
        for row in work:
            insert(row)
    return pivots.values(), indices


def leading_multiples(model, degrees, a, b, degree, precision):
    pivots, indices = multiple_pivot_layers(model, degrees, a, b, degree, precision)
    return [row[0] for row in pivots], indices


def deep_branches(model, degrees):
    for a, b in ((3, 5), (2, 3), (3, 4)):
        rows, indices = leading_multiples(model, degrees, a, b, 3, 16)
        assert len(rows) == 64*31
        # Each active original coordinate maps to a single parameter of the leaf.
        for group in ((10, 14), (18,)):
            coordinates = {3: 0, 19: 2, 22: 3, **dict.fromkeys(group, 1)}
            small = list(combinations_with_replacement(range(4), 3))
            masks = [0]*len(small)
            for monomial, j in indices.items():
                if all(i in coordinates for i in monomial):
                    key = tuple(sorted(coordinates[i] for i in monomial))
                    masks[small.index(key)] |= 1 << j
            restricted = np.array([[(row & mask).bit_count() % 2 for mask in masks] for row in rows])
            target = np.zeros(len(small), dtype=np.int64)
            target[small.index((0, 0, 1))] = 1
            basis = row_basis(restricted)
            assert len(row_basis(np.vstack((basis, target)))) == len(basis)


def verify():
    model, W, degrees = chart()
    n = len(W)
    E = np.eye(n, dtype=np.int64)
    y0 = E[[11, 12, 13, 15]]
    y1 = E[[18, 19, 20, 22]]
    y2 = E[[25, 26, 27, 28]]
    observable = np.vstack((y0-y1, y0-y2, E[[0, 23]])) @ W
    assert not observable[:, :4].any() and not (observable % 2).any()
    observable //= 2
    # Slopes 0, 1, 2 and integral coefficient valuations permit comparison
    # changes only at half-integers. One interior weight covers each interval.
    for a, b, expected in ((1, 3, (2, 3)), (1, 2, (0, 1, 2, 3)), (2, 3, (0, 1, 3))):
        leaves = geometric_cover(digits(model, degrees, a, b, 1)[:, 0], n, nonzero=range(4))
        images = np.vstack([(observable @ basis % 2).T for basis, _ in leaves])
        assert np.array_equal(row_basis(images), np.eye(10, dtype=np.int64)[list(expected)])
        if 2*a > b:
            spaces = {tuple(tuple(np.flatnonzero(col)) for col in basis.T) for basis, _ in leaves}
            assert spaces == {((3,), (10, 14), (19,), (22,)), ((3,), (18,), (19,), (22,))}
    assert not geometric_cover(digits(model, degrees, 1, 1, 1)[:, 0], n, nonzero=range(4))
    print('0 < h < 1. Both anchors and the Y0-Y2 difference vanish at the first normal order.')
    deep_branches(model, degrees)
    assert np.array_equal(observable[:, [19, 22]] % 2, np.eye(10, dtype=np.int64)[:, [1, 3]])
    print('Above h=1/2, the center is X1^2 and leading cubics leave only the plane spanned by e19 and e22.')


if __name__ == '__main__':
    verify()
