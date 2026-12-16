"""Exclude local denominators at absolute dyadic ramification indices one through three."""
from itertools import combinations_with_replacement
import numpy as np

from octic_1345_divided_quartic import verify as quartic
from octic_1345_dyadic_directions import chart, digits, geometric_cover, weighted_rows


def first_lift_cover(model, degrees, e):
    """Necessary residue spaces after one lift with arbitrary unit 2/pi**e."""
    layers = digits(model, degrees, 1, e, 2)
    twist = np.zeros_like(layers[:, 0])
    for i, (_, order) in enumerate(weighted_rows(model, degrees, 1, e)):
        # With 2/pi**e = 1 + pi*s modulo pi**2, a minimum-weight
        # term of binary valuation k acquires the correction k*s.
        twist[i] = (((order-degrees)//e) % 2)*layers[i, 0]
    return geometric_cover(layers[:, 0], 31, nonzero=range(4),
                           first_order=layers[:, 1], first_order_extra=twist)


def verify():
    model, _, degrees = chart()
    quartic(model, degrees)
    n = 31
    for e in (2, 3):
        # h <= 1/2 and h in (1/e)*Z force min v_pi(z) = 1.
        leaves = first_lift_cover(model, degrees, e)
        assert len(leaves) == 1
        basis, residual = leaves[0]
        expected = [3] if e == 2 else [3, 22]
        assert np.array_equal(basis, np.eye(n, dtype=np.int64)[:, expected]) and not residual.any()
    # At e=2 every normal residue vanished. At e=3 only z22 can attain
    # valuation one in uniformizer units. The other normals are divisible by pi^2.
    weights = np.full(n, 2, dtype=np.int64)
    weights[:4] = 1
    weights[3], weights[22] = 0, 1
    pairs = np.array(list(combinations_with_replacement(range(n), 2)))
    order = weights[pairs].sum(axis=1)
    leading = digits(model, order, 1, 3, 1)[:, 0]
    leaves = geometric_cover(leading, n, nonzero=(3,))
    assert all(not basis[22].any() for basis, _ in leaves)
    print('Every nonzero-t denominator on support 1345 needs absolute dyadic ramification at least four.')


if __name__ == '__main__':
    verify()
