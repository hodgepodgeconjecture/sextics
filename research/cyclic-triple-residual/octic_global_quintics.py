"""Test global quintic relations from specified multipliers of the full quartic basis."""
from math import comb

import numpy as np

from octic_global_hilbert import insert_binary
from octic_global_quartics import bit_indices, packed, quartic_basis, sparse_bits
from octic_quartic_jets import monomials


def half_restrictions(data, center):
    """The restrictions of the undivided quartic products are all even on the plane."""
    half = np.zeros((len(data.columns), len(data.forms)), dtype=int)
    for m, t in enumerate(monomials(35, 2)):
        if t[-1] < 3:
            positions = np.flatnonzero(np.isin(data.columns[m], center))
            slots = np.searchsorted(center, data.columns[m, positions])
            for i, row in enumerate(data.forms):
                half[m, i] = sum(int((row[j] >> 1) & 1) << int(k) for j, k in zip(positions, slots))
    return half


def shared_rows(data, selected, multiplier, center, half):
    """Cancel all columns that only this multiplier can contribute to."""
    other = set(selected) - {multiplier}
    shared = np.array([i for i, t in enumerate(data.terms) if any(j in other for j in t)])
    private = np.ones(len(data.terms), dtype=bool)
    private[shared] = False
    order = np.r_[shared, np.flatnonzero(private)]
    positions = np.argsort(order)
    supports = [np.flatnonzero(row % 2) for row in data.forms]
    width = len(center)
    pivots = {}
    for i, (m, q) in enumerate(data.products):
        if i in data.divided:
            row = data.divided[i]
            residue = packed(row[order] % 2)
            side = packed((row[center] >> 1) % 2)
        else:
            residue = sparse_bits(positions[data.columns[m, supports[q]]], len(order))
            side = int(half[m, q])
        insert_binary(pivots, (residue << width) | side)
    assert len(pivots) == len(data.products)
    low = [v for k, v in pivots.items() if k < len(shared) + width]
    assert all(v >> width for v in low)
    return shared, low


def test_multipliers(data, selected):
    center = np.array([i for i, t in enumerate(data.terms) if t[-1] < 3])
    half = half_restrictions(data, center)
    targets = {t: i for i, t in enumerate(monomials(3, 5))}
    pivots, columns = {}, {}
    private_rank = 0
    for j in selected:
        shared, rows = shared_rows(data, selected, j, center, half)
        private_rank += len(data.products) - len(rows)
        destinations = []
        for i in shared:
            t = tuple(sorted((j, *data.terms[i])))
            destinations.append(len(targets) + columns.setdefault(t, len(columns)))
        destinations = np.array(destinations)
        side_map = ([targets[tuple(sorted((j, *data.terms[i])))] for i in center] if j < 3 else [])
        for row in rows:
            indices = bit_indices(row >> len(center), len(shared))
            value = sparse_bits(destinations[indices], len(columns) + len(targets))
            side = sum(1 << k for i, k in enumerate(side_map) if (row >> i) & 1)
            insert_binary(pivots, value | side)

    plane_rank = sum(k < len(targets) for k in pivots)
    rank = private_rank + len(pivots) - plane_rank
    s = len(selected)
    ceiling = 62 * (comb(37, 3) - comb(37 - s, 3)) - s * comb(62, 2)
    print('Multiplier indices', selected, 'binary rank', rank, 'rational ceiling', ceiling,
          'first divided plane rank', plane_rank, flush=True)
    return rank, ceiling, plane_rank


def main():
    data = quartic_basis()
    for selected, expected in (
        ((0, 1, 2), (105059, 105059, 0)),
        ((0, 1, 2, 26), (135904, 135904, 0)),
        ((0, 1, 2, 30), (135904, 135904, 0)),
        ((0, 1, 2, 3, 9, 14, 30), (216735, 216783, 0)),
    ):
        result = test_multipliers(data, selected)
        assert result == expected


if __name__ == '__main__':
    main()
