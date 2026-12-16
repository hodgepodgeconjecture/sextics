"""Raise coordinate valuation bounds on a discrete value group at the two octic residues."""

import numpy as np
import sympy as sp

from octic_dyadic_model import geometric_cover, integral_model, row_basis, substitute
from octic_endpoint_weights import weighted_initial_rows
from octic_moving_centers import N, PAIRS, cancel, family
from octic_moving_weights import center_multiples
from octic_plane_residues import pullback
from octic_third_index import MULTIPLIERS, cubic_initials
from octic_two_residue_points import unit_chart


def possible_units(forms, products, terms, weights, index, required):
    """An outer bound on the coordinates that can attain their present valuation floor."""
    quad_weight = weights[np.array(PAIRS)].sum(axis=1)
    initial = np.stack([row for _, row in weighted_initial_rows(forms, index, quad_weight)])
    term_indices = np.array(terms)
    cube_weight = weights[term_indices].sum(axis=1)
    cubics = cubic_initials(products, index, cube_weight)
    # On h=1, any cubic combination divisible by h yields another quadratic equation.
    assert terms[:len(PAIRS)] == [(0, *pair) for pair in PAIRS]
    pure = cancel(cubics[:, len(PAIRS):], cubics[:, :len(PAIRS)])
    quadrics = row_basis(np.vstack((initial, pure)))
    spaces = [b for b, _ in geometric_cover(quadrics, N, nonzero=(0,))
              if b[0].any() and (required is None or b[required].any())]
    if not spaces:
        return set()
    active = cubics.any(axis=0)
    term_indices = term_indices[active]
    cubics = cubics[:, active]
    possible = set()
    inverse = sp.Symbol('inverse')
    for space in spaces:
        chart, variables, coordinates = unit_chart(space, 0)
        # Terms containing a coordinate identically zero on this chart contribute nothing.
        keep = chart.any(axis=1)[term_indices].all(axis=1)
        restricted = cubics[:, keep]
        equations = pullback(restricted[restricted.any(axis=1)], term_indices[keep], chart, variables)
        if required is not None:
            chart_unit = sp.Symbol('chart_unit')
            equations.append(1 - chart_unit * coordinates[required])
            variables = (*variables, chart_unit)
        if list(sp.groebner(equations, inverse, *variables, modulus=2)) == [1]:
            continue
        possible.add(0)
        tests = {}
        for j, expr in enumerate(coordinates[1:], start=1):
            if expr == 0 or j in possible:
                continue
            if expr not in tests:
                ideal = [*equations, 1 - inverse * expr]
                tests[expr] = list(sp.groebner(ideal, inverse, *variables, modulus=2)) != [1]
            if tests[expr]:
                possible.add(j)
    return possible


def raise_floors(forms, products, terms, endpoint, index, weights, required=None):
    while True:
        if min(2 * weights[33:]) >= index and (endpoint == 0 or weights[34] >= index):
            return 'previous center exclusion'
        units = possible_units(forms, products, terms, weights, index, required)
        if not units:
            return 'empty leading system'
        improve = [j for j in range(1, N) if j not in units and 2 * weights[j] < 3 * index]
        if not improve:
            return None
        weights[improve] += 1


def check_index(forms, products, terms, endpoint, index):
    # Each integer weight represents a valuation in units of 1/index.
    floors = np.ones(N, dtype=int)
    floors[0] = 0
    result = raise_floors(forms, products, terms, endpoint, index, floors)
    if result:
        return result
    # Above P, all cases with both center valuations at least 1/2 are already excluded.
    assert endpoint == 0
    count = 0
    for m in range(min(floors[33:]), (index + 1) // 2):
        for required in (33, 34):
            if floors[required] > m:
                continue
            weights = floors.copy()
            weights[33:] = np.maximum(weights[33:], m)
            if not raise_floors(forms, products, terms, endpoint, index, weights, required):
                raise AssertionError(f'Unexcluded center chart at weight {m}/{index}, coordinate {required}')
            count += 1
    return f'{count} center charts excluded'


def main():
    change = np.eye(N, dtype=int)
    change[21, 7] = change[31, 12] = 1
    for endpoint in (0, 3):
        raw, _ = family(integral_model(), endpoint, (1, 1))
        forms = substitute(raw, change, 256)
        products, terms = center_multiples(forms.astype(np.uint8), MULTIPLIERS)
        for index in range(9, 19):
            reason = check_index(forms, products, terms, endpoint, index)
            print(f'Endpoint {endpoint}, index {index}: {reason}.', flush=True)


if __name__ == '__main__':
    main()
