"""Integral quadratic and cubic consequences and their local divided quartic jets."""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb

import numpy as np

from octic_complex_fibers import carry
from octic_dyadic_model import geometric_cover, linear_kernel, row_basis, substitute


@lru_cache(None)
def monomials(n, degree):
    return list(combinations_with_replacement(range(n), degree))


def divided_layers(digits, e, rounds):
    """Replace dependent rows by integral lifts divided by the uniformizer."""
    forms = digits.astype(np.uint8)
    extra = []
    for _ in range(rounds):
        pivots = {}
        independent = []
        divided = []
        for i, row in enumerate(np.packbits(forms[0], axis=1, bitorder='little')):
            value = int.from_bytes(row.tobytes(), 'little')
            relation = 1 << i
            while value:
                pivot = value.bit_length() - 1
                if pivot not in pivots:
                    pivots[pivot] = value, relation
                    independent.append(i)
                    break
                old_value, old_relation = pivots[pivot]
                value ^= old_value
                relation ^= old_relation
            if not value:
                indices = []
                while relation:
                    bit = relation & -relation
                    indices.append(bit.bit_length() - 1)
                    relation ^= bit
                total = carry(forms[:, indices].sum(axis=1, dtype=np.int32), e)
                assert not total[0].any()
                divided.append(total[1:].astype(np.uint8))
        if not divided:
            break
        layer = np.stack(divided, axis=1)
        extra.append(layer)
        forms = np.concatenate((forms[:-1, independent], layer), axis=1)
    return forms, extra


def rescale(digits, centers, e, precision):
    """Double the old exponents, scale transverse variables by the new root, divide by it."""
    n = 33
    weights = np.array([sum(j not in centers for j in term) for term in monomials(n, 2)])
    assert precision <= 2 * len(digits) - 1
    new = np.zeros((precision, *digits.shape[1:]), dtype=np.uint8)
    for i, old in enumerate(digits):
        for weight in (0, 1, 2):
            exponent = 2 * i + weight - 1
            cols = weights == weight
            if exponent < 0:
                assert not old[:, cols].any()
            elif exponent < precision:
                new[exponent][:, cols] = old[:, cols]
    forms, _ = divided_layers(new, e, 8)
    return forms


def quadratic_and_cubic(forms, e, precision, rounds):
    """Form all variable multiples and retain each successive family of divided cubics."""
    n = 33
    pairs, triples = monomials(n, 2), monomials(n, 3)
    index = {t: i for i, t in enumerate(triples)}
    assert precision <= len(forms)
    count = forms.shape[1]
    multiples = np.zeros((precision, n * count, len(triples)), dtype=np.uint8)
    for i in range(n):
        columns = [index[tuple(sorted((i,) + t))] for t in pairs]
        multiples[:, i * count:(i + 1) * count, columns] = forms[:precision]
    _, extra = divided_layers(multiples, e, rounds)
    assert extra and all(len(layer) >= 3 for layer in extra)
    cubics = np.concatenate([layer[:3] for layer in extra], axis=1)
    return ((forms[:3], pairs), (cubics, triples))


def shear(digits, terms, pivot, coordinates, e):
    """For each indicated old variable substitute its new variable plus the pivot."""
    index = {t: i for i, t in enumerate(terms)}
    degree = len(terms[0])
    for variable in coordinates:
        assert variable != pivot
        total = digits.astype(np.int32)
        for multiplicity in range(1, degree + 1):
            source = [i for i, t in enumerate(terms) if t.count(variable) == multiplicity]
            for k in range(1, multiplicity + 1):
                target = [index[tuple(sorted(tuple(j for j in terms[i] if j != variable)
                               + (variable,) * (multiplicity - k) + (pivot,) * k))] for i in source]
                total[:, :, target] += comb(multiplicity, k) * digits[:, :, source]
        digits = carry(total, e).astype(np.uint8)
    return digits


def quartic_jets(sources, n, centers, e, order=2):
    """Retain H_0 through transverse degree order and H_1 on the entire center.

    H ranges over raw quartics and integral sums of them divided once. Every
    divisibility test uses all quartic coefficients before taking restrictions.
    """
    transverse = [i for i in range(n) if i not in centers]
    terms = [tuple(sorted(a + b)) for k in range(order + 1)
             for a in combinations_with_replacement(centers, 4 - k)
             for b in combinations_with_replacement(transverse, k)]
    columns = {t: i for i, t in enumerate(terms)}
    width = len(terms)
    center_width = len(monomials(len(centers), 4))
    low_mask, center_mask = (1 << width) - 1, (1 << center_width) - 1
    for term in monomials(n, 4):
        if term not in columns:
            columns[term] = len(columns)
    pivots, jets = {}, {}

    def retain(value):
        while value:
            pivot = value.bit_length() - 1
            if pivot not in jets:
                jets[pivot] = value
                return
            value ^= jets[pivot]

    def divide(value, first, second):
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value, first, second
                return
            old, old_first, old_second = pivots[pivot]
            if e == 1:
                carry0 = value & old & low_mask
                second ^= ((first & old_first) ^ ((first ^ old_first) & carry0)) & center_mask
                first ^= carry0
            elif e == 2:
                second ^= value & old & center_mask
            value ^= old
            first ^= old_first
            second ^= old_second
        retain((first << center_width) | second)

    assert e >= 1
    for digits, basis in sources:
        assert len(digits) >= 3
        support = [np.flatnonzero(row).tolist() for row in digits[0]]
        for multiplier in reversed(monomials(n, 4 - len(basis[0]))):
            indices = [columns[tuple(sorted(multiplier + t))] for t in basis]
            local = [i for i, col in enumerate(indices) if col < width]
            center = [i for i in local if indices[i] < center_width]
            local_bits = [1 << indices[i] for i in local]
            center_bits = [1 << indices[i] for i in center]
            for i, row in enumerate(support):
                value = sum(1 << indices[j] for j in row)
                first = sum(local_bits[j] for j in np.flatnonzero(digits[1, i, local]))
                second = sum(center_bits[j] for j in np.flatnonzero(digits[2, i, center]))
                retain(((value & low_mask) << center_width) | (first & center_mask))
                divide(value, first, second)
    return np.array([[(v >> j) & 1 for j in range(center_width + width)]
                     for v in jets.values()], dtype=np.int64)


def cone_at_point(sources, point, e):
    """Compute a geometric cover for the next leading projective vector [scale:normals]."""
    n = 33
    pivot, *rest = point
    local = [(shear(f, t, pivot, rest, e), t) for f, t in sources]
    jets = quartic_jets(local, n, (pivot,), e)
    if jets[:, 1].any():
        return []
    jacobian = jets[:, 2:n + 1]
    kernel = linear_kernel(jacobian)
    k = kernel.shape[1]
    quadratic = substitute(jets[:, n + 1:], kernel, 2)
    system = np.column_stack((jets[:, 0], np.zeros((len(jets), k), dtype=int), quadratic))
    equations = row_basis(linear_kernel(jacobian.T).T @ system % 2)
    leaves = geometric_cover(equations, k + 1)
    result = []
    for space, residual in leaves:
        assert not len(residual)
        # The first row gives the scale. Remaining rows retain their old ambient indices.
        ambient = np.zeros((n + 1, space.shape[1]), dtype=int)
        ambient[0] = space[0]
        ambient[[i + 1 for i in range(n) if i != pivot]] = kernel @ space[1:] % 2
        result.append(row_basis(ambient.T).T)
    return result
