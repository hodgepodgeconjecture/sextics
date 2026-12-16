"""Replay the dyadic ramification exclusions on the full invariant support 1345."""
import argparse
from itertools import combinations_with_replacement

import numpy as np

from octic_1345_dyadic_directions import chart, digits, geometric_cover
from octic_1345_small_ramification import first_lift_cover


def possible_children(model, weights, first, pairs, e, all_supports):
    """Increase the valuation of every coordinate that vanishes on a covering space."""
    w = np.array(weights)
    degrees = w[pairs].sum(axis=1)
    center = np.flatnonzero(w[:4] == 0)
    normal = 4 + np.flatnonzero(w[4:] == first)
    supports = set()
    for basis, _ in first_lift_cover(model, degrees, e):
        if basis[center].any() and basis[normal].any():
            supports.add(frozenset(np.flatnonzero(basis.any(axis=1))))
    if not all_supports:
        # A chart for a larger support includes every lift on a contained support.
        supports = {s for s in supports if not any(s < t for t in supports)}
    return {tuple(value + (i not in support) for i, value in enumerate(weights))
            for support in supports}


def exclude(model, first, e, all_supports=False, *, root=None):
    pairs = np.array(list(combinations_with_replacement(range(31), 2)))
    if root is None:
        root = (0,)*4 + (first,)*27
    frontier = {root}
    seen = set()
    widths = []
    while frontier:
        widths.append(len(frontier))
        children = set()
        for node in frontier:
            next_nodes = possible_children(model, node, first, pairs, e, all_supports)
            # A non-shrinking chart is unresolved. Never count it as an exclusion.
            if node in next_nodes:
                raise RuntimeError(f'Unresolved weight vector at index {e}: {node}')
            children.update(next_nodes)
        seen.update(frontier)
        frontier = children-seen
    return widths


def verify(all_supports=False, through=4):
    index_name = {4: 'four', 5: 'five', 6: 'six'}[through]
    model, _, degrees = chart(nonzero_t=False)
    assert model.shape == (63, 496)
    # If v_2(z_i) >= 1 for every normal, write z=2u with integral u.
    # This check also handles z=0 and imposes no nonzero requirement on u.
    at_one = digits(model, degrees, 1, 1, 1)[:, 0]
    assert not geometric_cover(at_one, 31, nonzero=range(4))
    expected = {(2, 1): [1], (3, 1): [1, 1], (3, 2): [1],
                (4, 1): [1, 2], (4, 2): [1, 3, 2, 2, 2, 2], (4, 3): [1]}
    if through >= 5:
        expected.update({(5, 1): [1, 2], (5, 2): [1, 1], (5, 3): [1, 1], (5, 4): [1]})
    if through >= 6:
        expected.update({(6, 1): [1, 2], (6, 2): [1, 4, 4], (6, 3): [1, 3],
                         (6, 4): [1, 2], (6, 5): [1]})
    for (e, first), reference in expected.items():
        widths = exclude(model, first, e, all_supports)
        if not all_supports:
            assert widths == reference
        print(f'Ramification {e}, normal order {first}/{e}, charts by depth {widths}.', flush=True)
    print(f'No support-1345 point through index {index_name}, for arbitrary t and residue degree.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-supports', action='store_true',
                        help='Also replay charts contained in a larger coordinate support.')
    parser.add_argument('--through', type=int, choices=(4, 5, 6), default=4,
                        help='Largest ramification index to verify.')
    args = parser.parse_args()
    verify(args.all_supports, through=args.through)
