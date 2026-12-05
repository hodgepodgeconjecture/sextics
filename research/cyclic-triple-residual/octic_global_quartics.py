"""Compute the full dyadically integral cubic and quartic row spaces on the section."""
from dataclasses import dataclass
from math import comb

import numpy as np

from octic_dyadic_model import integral_model, substitute
from octic_global_hilbert import insert_binary, section_basis
from octic_quartic_jets import monomials, quadratic_and_cubic


def packed(bits):
    return int.from_bytes(np.packbits(bits, bitorder='little').tobytes(), 'little')


def sparse_bits(indices, width):
    result = bytearray((width + 7) // 8)
    for j in indices:
        result[j >> 3] |= 1 << (int(j) & 7)
    return int.from_bytes(result, 'little')


def bit_indices(value, width):
    buffer = np.frombuffer(value.to_bytes((width + 7) // 8, 'little'), dtype=np.uint8)
    return np.flatnonzero(np.unpackbits(buffer, bitorder='little'))


def integral_quadrics(inclusion):
    forms = substitute(integral_model(), inclusion, 256)
    pivots = []
    for j in range(forms.shape[1]):
        i = len(pivots)
        candidates = np.flatnonzero(forms[i:, j] % 2)
        if not len(candidates):
            continue
        k = i + candidates[0]
        forms[[i, k]] = forms[[k, i]]
        forms[i] = forms[i] * pow(int(forms[i, j]), -1, 256) % 256
        factors = forms[:, j].copy()
        factors[i] = 0
        forms = (forms - factors[:, None] * forms[i]) % 256
        pivots.append(j)
        if len(pivots) == len(forms):
            break
    assert len(pivots) == 62
    return forms.astype(np.uint8), pivots


def product_columns(multipliers, source, terms):
    position = {t: j for j, t in enumerate(terms)}
    return np.array([[position[tuple(sorted(m + t))] for t in source] for m in multipliers])


def check_cubics(forms, n):
    digits = np.stack([(forms >> i) % 2 for i in range(8)])
    (_, pairs), (divided, triples) = quadratic_and_cubic(digits, 1, 6, 3, n=n)
    columns = product_columns([(i,) for i in range(n)], pairs, triples)
    basis = {}
    supports = [np.flatnonzero(row % 2) for row in forms]
    for group in columns:
        for support in supports:
            insert_binary(basis, sparse_bits(group[support], len(triples)))
    for row in divided[0]:
        insert_binary(basis, packed(row))
    assert len(basis) == n * 62
    print('Cubic rank', len(basis), flush=True)


@dataclass
class QuarticBasis:
    forms: np.ndarray
    columns: np.ndarray
    products: list
    divided: dict
    terms: list


def check_h_powers(basis, relation_width, terms):
    """Rank the first multiplication maps using the saturated quartic row space."""
    # The row construction stores its relation coefficients in the low bits.
    equations = {j - relation_width: v >> relation_width for j, v in basis.items()}
    index = {t: j for j, t in enumerate(terms)}
    for power, expected in ((3, 35), (2, 568), (1, 5600)):
        pivots = equations.copy()
        # h=a-c reduces to a+c. Enumerate surviving terms of its binary power.
        shifts = [(0,) * k + (2,) * (power - k)
                  for k in range(power + 1) if comb(power, k) % 2]
        for term in monomials(35, 4 - power):
            value = sum(1 << index[tuple(sorted(term + shift))] for shift in shifts)
            insert_binary(pivots, value)
        rank = len(pivots) - len(equations)
        assert rank == expected
        print('Rank of multiplication into degree four by h to power', power, rank, flush=True)


def quartic_basis(normal_only=False, verify_h_powers=False):
    if not __debug__:
        raise RuntimeError('Run this verifier with Python assertions enabled.')
    inclusion = np.eye(36, dtype=int)[:, 4:] if normal_only else section_basis()
    n = inclusion.shape[1]
    forms, pivots = integral_quadrics(inclusion)
    check_cubics(forms, n)
    pairs, terms = monomials(n, 2), monomials(n, 4)
    columns = product_columns(pairs, pairs, terms)

    # Q_i Q_j = Q_j Q_i removes one distinct row for every pair of generators.
    pivot_generator = {j: i for i, j in enumerate(pivots)}
    products = [(m, i) for m in range(len(pairs))
                for i in range(pivot_generator.get(m, len(forms) - 1) + 1)]
    count = len(products)
    assert count == 62 * comb(n + 1, 2) - comb(62, 2)
    supports = [np.flatnonzero(row % 2) for row in forms]
    divided = {}
    basis = {}
    pending = list(range(count))
    ranks = []
    for step in range(8):
        dependencies = []
        for i in pending:
            if i in divided:
                residue = packed(divided[i] % 2)
            else:
                m, q = products[i]
                residue = sparse_bits(columns[m, supports[q]], len(terms))
            value = (residue << count) | (1 << i)
            while value.bit_length() > count:
                j = value.bit_length() - 1
                if j not in basis:
                    basis[j] = value
                    break
                value ^= basis[j]
            else:
                dependencies.append((i, value))
        ranks.append(len(basis))
        if not dependencies:
            break
        assert step < 7
        replacements = {}
        for i, relation in dependencies:
            total = np.zeros(len(terms), dtype=np.uint8)
            for index in bit_indices(relation, count):
                if index in divided:
                    total += divided[index]
                else:
                    m, q = products[index]
                    total[columns[m]] += forms[q]
            assert not (total % 2).any()
            replacements[i] = total // 2
        divided.update(replacements)
        pending = [i for i, _ in dependencies]

    assert len(basis) == count
    expected = [30356, 30844, 30845] if normal_only else [36708, 37169]
    assert ranks == expected
    print('Quartic ranks in', n, 'variables', *ranks, flush=True)
    if not normal_only:
        center = [i for i, term in enumerate(terms) if term[-1] < 3]
        center_pairs = [i for i, term in enumerate(pairs) if term[-1] < 3]
        assert not (forms[:, center_pairs] % 2).any()
        assert all(not (row[center] % 2).any() for row in divided.values())
        print('Restriction of the saturated quartic rows to the binary center plane has rank zero.', flush=True)
        if verify_h_powers:
            check_h_powers(basis, count, terms)
    return QuarticBasis(forms, columns, products, divided, terms)


if __name__ == '__main__':
    quartic_basis(verify_h_powers=True)
    quartic_basis(normal_only=True)
