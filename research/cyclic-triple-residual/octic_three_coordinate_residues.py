"""Check the remaining three-coordinate reductions in the full invariant octic model over Q5."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

import numpy as np

from octic_equations import cross
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, second_digit
from octic_rational_shear_final import finite_digits
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination
from octic_shear_pole_tests import independent_columns, leading_blocks, pole_slice
from octic_source_lift import algebra
from octic_unramified_shear_families import affine_space, families, rational_points


def denominator_candidates(forms, polar, counts):
    annihilators = [kernel(B.T).T for _, B in families()]
    positions = {pair: j for j, pair in enumerate(combinations_with_replacement(range(36), 2))}
    coords = np.array([(1, a, b) for a, b in product(range(1, P), repeat=2)], dtype=np.int64).T
    i, j = np.triu_indices(3)
    monomials = coords[i]*coords[j]
    for support in combinations(range(36), 3):
        counts['tested'] += coords.shape[1]
        if support == (20, 21, 22):
            continue  # Entire binary plane already excluded.
        cols = [positions[support[k], support[l]] for k, l in zip(i, j)]
        values = forms[:, cols] @ monomials
        possible = ~(values % P).any(axis=0)
        for A in annihilators:
            possible &= (A[:, support] @ coords % P).any(axis=0)
        for col in np.flatnonzero(possible):
            counts['base'] += 1
            p = np.zeros(36, dtype=np.int64)
            p[list(support)] = coords[:, col]
            _, pivots = reduced_rows(np.column_stack((polar @ p, -(values[:, col] // P))))
            if 36 in pivots:
                continue
            counts['through25'] += 1
            space = affine_space(*second_digit(forms, p))
            if space is not None:
                counts['affine'] += 1
                yield p, space


def exclude_pole_directions(p, D, R, ds, ns, syzygies, multiples):
    """Check integral numerators, then all permitted leading vectors of a numerator with a pole."""
    d = linear_combination(ds, p)
    target = cross(d, field_sum(ns, p))
    columns = [cross(d, s) for s in syzygies] + multiples
    assert len(columns) in reduced_rows(algebra.basis_matrix([*columns, target]))[1]
    blocks = leading_blocks(ds, syzygies, multiples, p, D, residual=target)
    if not blocks:
        return 0
    dimension = len(blocks[0])
    for u in rational_points(dimension):
        space = pole_slice(blocks, u, D, R)
        if space is not None:
            assert next(finite_digits(*space), None) is None
    return dimension


def verify():
    forms, _ = denominator_model(keep=4)
    polar = polar_matrices(forms, 36)
    ds, ns = integral_pairs()
    S, F = independent_columns()
    counts = Counter()
    supports = Counter()
    dimensions = Counter()
    for p, (D, R) in denominator_candidates(forms, polar, counts):
        support = tuple(np.flatnonzero(p))
        supports[support] += 1
        dimensions[exclude_pole_directions(p, D, R, ds, ns, S, F)] += 1
    expected = {(19, 20, 21), (19, 20, 22), (19, 21, 22),
                (20, 21, 24), (20, 22, 24), (21, 22, 24)}
    assert supports == {s: 16 for s in expected}
    assert (counts['tested'], counts['base'], counts['through25'], counts['affine']) == (114240, 6308, 128, 96)
    assert dimensions == {0: 64, 1: 32}
    print(dict(counts), 'leading space dimensions:', dict(dimensions), 'joint corrections: 0', flush=True)


if __name__ == '__main__':
    verify()
