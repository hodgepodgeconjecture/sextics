"""Test the second octic residue with v(a) >= 2/3 and v(b) = 2/3."""
from fractions import Fraction as F
from heapq import heappop, heappush
from math import lcm

import numpy as np
import sympy as sp

from octic_dyadic_model import geometric_cover, integral_model, substitute
from octic_endpoint_weights import ORDERS, valuation_faces, weighted_initial_rows
from octic_moving_centers import family
from octic_moving_weights import N, PAIRS, center_multiples
from octic_plane_residues import pullback
from octic_two_residue_points import unit_chart


CENTER_WEIGHT = F(2, 3)
MULTIPLIERS = (0, 33, 34, 2, 6, 9, 13, 15, 19)


def integral_weights(axes, point, terms):
    weights = [a * point[0] + b * point[1] + c for a, b, c in axes]
    scale = lcm(*(w.denominator for w in weights))
    values = np.array([int(scale * w) for w in weights])
    return scale, values[terms].sum(axis=1)


def cubic_initials(forms, scale, weights):
    """Cancel pivots of the same column, in increasing order of weighted valuation."""
    rows = forms.copy()
    assert rows.dtype == np.uint8
    pending = []
    pivots = {}
    initial = []

    def enqueue(i):
        orders = scale * ORDERS[rows[i]] + weights
        j = int(orders.argmin())
        value = int(orders[j])
        if value < 8 * scale:
            heappush(pending, (value, i, j))

    for i in range(len(forms)):
        enqueue(i)
    while pending:
        value, i, j = heappop(pending)
        if j in pivots:
            k, power, inverse = pivots[j]
            assert int(rows[i, j]) % (1 << power) == 0
            factor = (int(rows[i, j]) >> power) * inverse % 256
            rows[i] -= np.uint8(factor) * rows[k]
            enqueue(i)
        else:
            power = int(ORDERS[rows[i, j]])
            pivots[j] = i, power, pow(int(rows[i, j]) >> power, -1, 256)
            initial.append((scale * ORDERS[rows[i]] + weights == value).astype(np.uint8))
    return np.array(initial)


def test_weights(forms, fine):
    axes = [(0, 1, 0)] * N
    axes[0] = (0, 0, 0)
    axes[33] = axes[34] = (0, 0, CENTER_WEIGHT)
    if fine:
        axes[7], axes[28] = (1, 0, 0), (2, 0, -1)
        lo, hi = CENTER_WEIGHT, F(3, 4)
        corners = [(lo, lo), (hi, hi), (hi, F(1)), (lo, F(1))]
        obligatory = (0, 7, 28, 34)
        cuts = ()
    else:
        axes[28] = (1, 0, 0)
        lo, hi = F(1, 4), F(1, 2)
        corners = [(lo, hi), (hi, hi), (hi, F(1)), (lo, F(1))]
        obligatory = (0, 28, 34)
        cuts = ((1, 0, -F(1, 3)), (1, -2, 1))
    others = [j for j in range(1, 33) if j not in obligatory]
    products, terms = center_multiples(forms.astype(np.uint8), MULTIPLIERS)
    types = {tuple(map(sum, zip(*(axes[j] for j in t)))) for t in terms}
    pairs, triples = np.array(PAIRS), np.array(terms)
    count = survivors = 0
    inverse = sp.Symbol('inverse')
    for x, y in valuation_faces(corners, types, 3, cuts=cuts):
        if not (lo < x < hi and (x if fine else hi) < y <= 1):
            continue
        count += 1
        scale, weights = integral_weights(axes, (x, y), pairs)
        equations = np.stack([row for _, row in weighted_initial_rows(forms, scale, weights)])
        spaces = [b for b, _ in geometric_cover(equations, N, nonzero=(0,))
                  if all(b[j].any() for j in obligatory) and (y == 1 or b[others].any())]
        if not spaces:
            continue
        initials = cubic_initials(products, *integral_weights(axes, (x, y), triples))
        for space in spaces:
            chart, variables, coords = unit_chart(space, 0)
            constraints = pullback(initials, terms, chart, variables)
            units = [1] if y == 1 else set(coords[j] for j in others) - {0}
            for unit in units:
                required = unit * sp.prod(coords[j] for j in obligatory)
                ideal = [*constraints, 1 - inverse * required]
                if list(sp.groebner(ideal, inverse, *variables, modulus=2)) == [1]:
                    continue
                if fine:
                    raise AssertionError(f'Unexcluded refined weights {(x, y)}')
                # The split walls above make these implications constant on every face.
                assert F(1, 3) < x < F(1, 2) and 2 * y == 1 + x
                vanishing = {coords[j] for j in others if j != 7} | {coords[7]**2 - coords[28]}
                witness = sp.Symbol('witness')
                for expr in vanishing - {0}:
                    localized = [*ideal, 1 - witness * expr]
                    assert list(sp.groebner(localized, witness, inverse, *variables, modulus=2)) == [1]
                survivors += 1
    print(f'{"Refined" if fine else "First"} weights: {count} strata, {survivors} surviving charts.', flush=True)
    return count, survivors


def main():
    raw, _ = family(integral_model(), 3, (1, 1))
    change = np.eye(N, dtype=int)
    change[21, 7] = change[31, 12] = 1
    forms = substitute(raw, change, 256)
    assert test_weights(forms, fine=False) == (324, 3)
    assert test_weights(forms, fine=True) == (296, 0)
    print('Q excluded when v(a) >= 2/3 and v(b) = 2/3.')


if __name__ == '__main__':
    main()
