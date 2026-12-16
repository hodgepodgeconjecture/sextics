"""Bound the first normal order and direction on support 1345 at every dyadic index."""
from itertools import combinations_with_replacement

import numpy as np

from octic_1345_critical_quartics import pullback
from octic_1345_divided_quartic import verify as divided_quartic
from octic_1345_dyadic_directions import chart, digits, geometric_cover, leading_multiples
from octic_component_support import integral_basis, load_lift, monomial_fields, row_basis, substitute
from octic_shared_cubic import ordinary_blocks, ordinary_equations, primitive


def check_zero_chart(W):
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in (1, 3, 4, 5)]
    denominator, numerator, _ = load_lift()
    ds, ns, ks, multiples = ordinary_blocks(fields, denominator, numerator)
    rows, _ = ordinary_equations((ds[1:], ns[1:], ks, multiples))
    # t is twice coordinate 4 in the common W basis.
    assert W[0, 4] == 2 and np.count_nonzero(W[0]) == 1
    zero_basis = np.delete(W[1:], 4, axis=1)
    model = integral_basis(primitive(rows), 300, 30)
    model = integral_basis(substitute(model, zero_basis, 2**30), 30, 24)
    assert model.shape == (66, 465)
    pairs = np.array(list(combinations_with_replacement(range(30), 2)))
    degrees = (pairs >= 4).sum(axis=1)
    leading = digits(model, degrees, 2, 3, 1)[:, 0]
    spaces = geometric_cover(leading, 30, nonzero=range(4))
    assert spaces and all(np.array_equal(np.flatnonzero(B[:4].any(axis=1)), [3])
                          for B, _ in spaces)
    return divided_quartic(model, degrees, zero_t=True)


def check_small_orders(model, degrees):
    directions = np.eye(31, dtype=np.int64)
    mixed = directions[10] + directions[14] + directions[20]
    planes = [directions[[22, 24, 29]], np.vstack((mixed, directions[[22, 24]]))]
    leading = digits(model, degrees, 1, 3, 1)[:, 0]
    for B, _ in geometric_cover(leading, 31, nonzero=range(4)):
        projected = B.copy()
        projected[:4] = 0
        assert any(len(row_basis(np.vstack((P, projected.T)))) == len(P) for P in planes)

    cubics, indices = leading_multiples(model, degrees, 1, 2, 3, 12)
    assert len(cubics) == 63*31
    # In plane coordinates (A,B,C), the first plane forces B=C=0.
    # The second forces C=0 and then A^2 B=0.
    required = [[[(1, 1, 1)], [(2, 2, 2)]],
                [[(2, 2, 2)], [(0, 0, 1), (1, 2, 2)]]]
    for plane, equations in zip(planes, required, strict=True):
        terms, restricted = pullback(cubics, indices, plane.T)
        matrix = np.array([[(row >> i) & 1 for i in range(len(terms))]
                           for row in restricted], dtype=np.int64)
        for equation in equations:
            target = np.array([m in equation for m in terms], dtype=np.int64)
            assert len(row_basis(np.vstack((matrix, target)))) == len(row_basis(matrix))
    print('Below h=1/2 the cubic test leaves e22 and e10+e14+e20.', flush=True)


def check_quartic_directions(model, degrees):
    quartics, indices = leading_multiples(model, degrees, 1, 2, 4, 6)
    assert len(quartics) == 63*496 - 63*62//2
    for support, excluded in [((22,), False), ((10, 14, 20), True)]:
        evaluation = sum(1 << indices[m] for m in combinations_with_replacement(support, 4))
        assert any((row & evaluation).bit_count() % 2 for row in quartics) == excluded
    print('At every index, h<1/2 forces the single projective first normal e22.')


if __name__ == '__main__':
    model, W, degrees = chart(nonzero_t=False)
    L0, L1, L2 = W[[11, 12, 13, 15]], W[[18, 19, 20, 22]], W[[25, 26, 27, 28]]
    differences = np.vstack((L0-L1, L0-L2))
    assert not differences[:, :4].any() and not (differences % 2).any()
    assert np.array_equal(differences[:, 22]//2, [0, 0, 0, -1, 0, 0, 0, 0])
    check_small_orders(model, degrees)
    check_zero_chart(W)
    check_quartic_directions(model, degrees)
