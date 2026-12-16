"""Measure what all degree-four multiples of the 64 quadrics detect at h=1/2."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from itertools import combinations_with_replacement, product
from math import comb, prod

import numpy as np
import sympy as sp

from octic_1345_dyadic_directions import chart, digits, geometric_cover, leading_multiples


def pullback(rows, indices, basis):
    dimension = basis.shape[1]
    degree = len(next(iter(indices)))
    small = list(combinations_with_replacement(range(dimension), degree))
    small_index = {m: i for i, m in enumerate(small)}
    masks = [0]*len(small)
    coordinates = [np.flatnonzero(r).tolist() for r in basis]
    active = [i for i, entries in enumerate(coordinates) if entries]
    for m in combinations_with_replacement(active, degree):
        for value in product(*(coordinates[i] for i in m)):
            masks[small_index[tuple(sorted(value))]] ^= 1 << indices[m]
    total = 0
    for mask in masks:
        total |= mask
    pivots = {}
    for row in rows:
        active_terms = row & total
        if not active_terms:
            continue
        value = sum(((active_terms & mask).bit_count() % 2) << i for i, mask in enumerate(masks))
        while value:
            pivot = value.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return small, pivots.values()


def shared_quartic_planes(path, W, precision):
    """Expand the normalized quartic on the half-weight chart, with rho squared equal to two."""
    data = json.loads(path.read_text())
    assert len(data['quartic']) == 1290
    changed = defaultdict(int)
    for monomial, coefficient in data['quartic']:
        for term in product(*(np.flatnonzero(W[i]) for i in monomial)):
            factor = prod(int(W[i, j]) for i, j in zip(monomial, term, strict=True))
            changed[tuple(sorted(map(int, term)))] += coefficient*factor
    def weight(m, value):
        return 2*((value & -value).bit_length()-1) + sum(i >= 4 for i in m)
    orders = {m: weight(m, v) for m, v in changed.items() if v}
    minimum = min(orders.values())
    support = [m for m, order in orders.items() if order == minimum]
    assert minimum == 11 and support == [(2, 4, 14, 17)]
    terms = list(combinations_with_replacement(range(len(W)), 4))
    indices = {m: i for i, m in enumerate(terms)}
    planes = np.zeros((precision, len(terms)), dtype=np.uint8)
    for m, order in orders.items():
        shift = order-minimum
        value = changed[m]
        odd = value // (value & -value)
        for k in range(shift, precision, 2):
            planes[k, indices[m]] = (odd >> ((k-shift)//2)) & 1
    return planes


def shared_leading_term(path, W, spaces):
    planes = shared_quartic_planes(path, W, 1)
    terms = list(combinations_with_replacement(range(len(W)), 4))
    support = [terms[i] for i in np.flatnonzero(planes[0])]
    for basis, _ in spaces:
        assert any(not basis[i].any() for i in support[0])
    print('The separately normalized shared quartic vanishes on every quadratic covering space.')


def verify(unscaled=False, shared=None):
    model, W, degrees = chart()
    if unscaled:
        rows, indices = leading_multiples(model, degrees, 0, 1, 4, 3)
        assert len(rows) == 64*496-comb(64, 2) == 29728
        center = sum(1 << indices[m] for m in combinations_with_replacement(range(4), 4))
        assert not any(row & center for row in rows)
        print('All saturated quartic multiples vanish on the unscaled four-coordinate center.')
        return
    rows, indices = leading_multiples(model, degrees, 1, 2, 4, 6)
    assert len(rows) == 64*496-comb(64, 2) == 29728
    assert not any(row & (1 << indices[(22,)*4]) for row in rows)
    leading = digits(model, degrees, 1, 2, 1)[:, 0]
    spaces = geometric_cover(leading, 31, nonzero=range(4))
    if shared is not None:
        shared_leading_term(shared, W, spaces)
    counts = Counter()
    for basis, quadrics in spaces:
        dimension = basis.shape[1]
        x = sp.symbols(f'x:{dimension}')
        center = [sum(t for t, bit in zip(x, row) if bit) for row in basis[:4]]
        small, restrictions = pullback(rows, indices, basis)
        terms = [prod(x[i] for i in m) for m in small]
        qterms = [x[i]*x[j] for i, j in combinations_with_replacement(range(dimension), 2)]
        equations = [sum(term for i, term in enumerate(terms) if row >> i & 1) for row in restrictions]
        equations.extend(sum(term for bit, term in zip(row, qterms) if bit) for row in quadrics)
        for i, coord in enumerate(center):
            if coord == 0:
                continue
            chart_eq = equations+center[:i]+[coord-1]
            ideal = sp.groebner(chart_eq, *x, modulus=2, order='grevlex')
            if list(ideal) == [1]:
                counts['empty'] += 1
            elif ideal.is_zero_dimensional:
                counts['finite'] += 1
            else:
                counts['positive-dimensional'] += 1
    assert counts == {'empty': 2, 'finite': 15, 'positive-dimensional': 15}
    print('Critical quadratic cover, with all divided quartic multiples:', dict(counts))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--unscaled', action='store_true', help='Test the original center before scaling the normals.')
    group.add_argument('--shared-quartic', type=Path, help='Also check the quartic exported by octic_shared_quartic.py.')
    args = parser.parse_args()
    verify(args.unscaled, args.shared_quartic)
