"""Exclude all six ramified quadratic completions of Q_2 in the ordinary base family."""
import numpy as np

from nonic_common_field import coefficient_system
from nonic_dyadic_denominators import binary_echelon, packed_residues, primitive_residues, transform_quadrics
from nonic_varying_cubic_obstruction import rational_quadrics


def ramified_basis(top, slope, a, b):
    """Reduce pairs representing x+y*pi, with pi^2=2*a+2*b*pi and a odd."""
    pivots = {}
    for original, companion in zip(top, slope, strict=True):
        x, y = list(original), list(companion)
        while True:
            mask = sum((v % 2) << i for i, v in enumerate(x))
            if not mask:
                assert any(x) or any(y)
                # Multiplication by a/pi preserves the zero set and is integral
                # on this row since every constant coefficient of the pair is even.
                x, y = [a*t-b*s for s, t in zip(x, y)], [s//2 for s in x]
                continue
            i = (mask & -mask).bit_length()-1
            if i not in pivots:
                pivots[i] = x, y
                break
            u, v = pivots[i]
            x = [s-t for s, t in zip(x, u)]
            y = [s-t for s, t in zip(y, v)]
    return zip(*pivots.values())


def tangent_lifts(top, slope, roots):
    n = roots.shape[1]
    i, j = np.triu_indices(n)
    red = np.array([[c % 2 for c in row] for row in top], dtype=np.uint8)
    companion = np.array([[c % 2 for c in row] for row in slope], dtype=np.uint8)
    upper = np.zeros((len(top), n, n), dtype=np.uint8)
    upper[:, i, j] = red
    polar = (upper + upper.transpose(0, 2, 1)) % 2
    jacobians = (roots @ polar % 2).transpose(1, 0, 2)
    rhs = (roots[:, i]*roots[:, j]) @ companion.T % 2
    # For v+pi*h modulo pi^2, ordinary even integer values are already zero.
    # The term of order pi is J_top(v)*h + slope(v).
    keep = [v for v, J, y in zip(roots, jacobians, rhs)
            if n not in binary_echelon(np.column_stack((J, y)))[1]]
    return np.array(keep, dtype=np.uint8).reshape(-1, n)


def change_lattice(top, slope, span, pivots, a, b):
    n, rank = span.shape
    complement = [i for i in range(n) if i not in pivots]
    assert np.array_equal(span[pivots], np.eye(rank, dtype=np.uint8))
    base = np.column_stack((span, np.eye(n, dtype=np.int64)[:, complement]))
    x = np.array(transform_quadrics(top, base), dtype=object)
    y = np.array(transform_quadrics(slope, base), dtype=object)
    i, j = np.triu_indices(n)
    powers = (i >= rank).astype(int) + (j >= rank)
    # Multiply coefficients of each monomial by pi once per complementary coordinate.
    for exponent in (1, 2):
        select = powers >= exponent
        v, w = x[:, select], y[:, select]
        x[:, select], y[:, select] = 2*a*w, v+2*b*w
    base[:, rank:] = 0
    return x.tolist(), y.tolist(), base.astype(np.uint8)


def check_field(rows, a, b):
    n = 28
    original = np.eye(n, dtype=np.uint8)
    top, slope = rows, [[0]*len(r) for r in rows]
    for step in range(7):
        top, slope = ramified_basis(top, slope, a, b)
        roots = packed_residues(top, n)
        candidates = primitive_residues(roots, original)
        if step == 6:
            assert not len(candidates)
            print(f'pi^2=2*({a})+2*({b})*pi: no primitive residue in model six.', flush=True)
            return
        span, pivots = binary_echelon(candidates)
        if len(pivots) == n:
            assert step == 5
            lifts = tangent_lifts(top, slope, candidates)
            assert len(lifts) == (4 if b else 16)
            span, pivots = binary_echelon(lifts)
        assert 0 < len(pivots) < n
        top, slope, change = change_lattice(top, slope, span.T, pivots, a, b)
        original = original @ change % 2


def quadratic_test(rows):
    for a, b in ((1, 0), (3, 0), (5, 0), (7, 0), (-1, 1), (-3, 1)):
        check_field(rows, a, b)


if __name__ == '__main__':
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    quadratic_test(rational_quadrics(third+fourth, n, (6468, 1813, 28)))
