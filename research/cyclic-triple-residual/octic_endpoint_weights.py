"""Exclude all remaining valuation pairs at the second center by weighted quadratic reductions."""
from fractions import Fraction
from itertools import combinations
from math import lcm

import numpy as np

from octic_dyadic_model import geometric_cover
from octic_quartic_jets import monomials, shear


CENTRAL = (0, 7, 28)
PAIRS = monomials(33, 2)
ORDERS = np.array([8 if i == 0 else (i & -i).bit_length() - 1 for i in range(256)])


def shear_fiber(forms):
    digits = np.stack([(forms >> i) % 2 for i in range(8)]).astype(np.uint8)
    digits = shear(digits, PAIRS, 7, (21,), 1)
    return (digits.astype(int) * (1 << np.arange(8))[:, None, None]).sum(axis=0)


def weights(s, r, mu):
    scale = lcm(s.denominator, r.denominator, mu.denominator)
    values = np.full(33, int(scale * mu))
    values[0], values[7], values[28] = 0, int(scale * r), int(scale * s)
    return scale, np.array([values[i] + values[j] for i, j in PAIRS])


def initial_rows(forms, s, r, mu):
    """Use integral row operations in the original variables and select least-weight terms."""
    scale, monomial_weights = weights(s, r, mu)
    yield from weighted_initial_rows(forms, scale, monomial_weights)


def weighted_initial_rows(forms, scale, monomial_weights):
    """Choose integral pivots for the specified monomial ordering."""
    rows = forms.copy()
    for i in range(len(rows)):
        orders = scale * ORDERS[rows[i:]] + monomial_weights
        minimum = orders.min()
        assert minimum < 8 * scale  # Unknown digits cannot enter any chosen initial form.
        position, pivot = np.argwhere(orders == minimum)[0]
        rows[[i, i + position]] = rows[[i + position, i]]
        initial = (scale * ORDERS[rows[i]] + monomial_weights == minimum)
        yield rows[i].copy(), initial.astype(int)
        power = int(ORDERS[rows[i, pivot]])
        tail = rows[i + 1:]
        assert not (tail[:, pivot] % (1 << power)).any()
        unit = int(rows[i, pivot]) >> power
        multiples = (tail[:, pivot] >> power) * pow(unit, -1, 256) % 256
        tail[:] = (tail - multiples[:, None] * rows[i]) % 256


def force_valuation_relation(forms):
    """Find a row with competing terms 2*h*z_27 and z_6^2, then verify the whole rectangle."""
    active = [PAIRS.index((0, 28)), PAIRS.index((7, 7))]
    corners = [(Fraction(s, 8), Fraction(r, 16)) for s in (3, 4) for r in (11, 12)]
    for row, initial in initial_rows(forms, Fraction(7, 16), Fraction(23, 32), Fraction(3, 4)):
        if not initial[active].all() or list(ORDERS[row[active]]) != [1, 0]:
            continue
        for s, r in corners:
            scale, wt = weights(s, r, Fraction(3, 4))
            margin = np.delete(scale * ORDERS[row] + wt - int(scale * 2 * r), active)
            assert margin.min() >= 0
            if r == Fraction(11, 16):
                assert margin.min() > 0
        return
    raise AssertionError('Missing the valuation relation on the full open rectangle.')


def evaluate(line, point):
    a, b, c = line
    return a * point[0] + b * point[1] + c


def clip(polygon, line, sign):
    """Closed half-plane clip with rational segment intersections."""
    result = []
    for p, q in zip(polygon, polygon[1:] + polygon[:1]):
        x, y = sign * evaluate(line, p), sign * evaluate(line, q)
        if x >= 0:
            result.append(p)
        if x * y < 0:
            result.append(tuple((x * b - y * a) / (x - y) for a, b in zip(p, q)))
    return result


def strata(types=None, max_offset=2):
    low, high, top = Fraction(11, 16), Fraction(3, 4), Fraction(1)
    rectangle = [(low, high), (high, high), (high, top), (low, top)]
    # Affine weights in (r,mu) of h, z_27, z_6, and each other variable.
    axes = [(0, 0, 0), (2, 0, -1), (1, 0, 0), (0, 1, 0)]
    ordinary = types is None
    if ordinary:
        types = {tuple(i + j for i, j in zip(x, y)) for x in axes for y in axes}
    points = valuation_faces(rectangle, types, max_offset)
    selected = [(r, mu) for r, mu in points if low < r < high and high < mu <= top]
    if ordinary:
        assert len(selected) == 12
    return selected


def valuation_faces(corners, types, max_offset, cuts=()):
    """Represent each face of the affine weight arrangement on a closed convex polygon."""
    # Include the polygon edges to distinguish boundary faces from their interiors.
    lines = set(cuts)
    for p, q in zip(corners, corners[1:] + corners[:1]):
        a, b, c = p[1] - q[1], q[0] - p[0], p[0] * q[1] - q[0] * p[1]
        d = a or b
        lines.add((Fraction(a, d), Fraction(b, d), Fraction(c, d)))
    for left, right in combinations(types, 2):
        a, b, c = (x - y for x, y in zip(left, right))
        if a == b == 0:
            continue
        for offset in range(-max_offset, max_offset + 1):
            d = a or b
            line = (Fraction(a, d), Fraction(b, d), Fraction(c + offset, d))
            vals = [evaluate(line, p) for p in corners]
            if min(vals) <= 0 <= max(vals):
                lines.add(line)
    lines = sorted(lines)
    polygons = [corners]
    for line in lines:
        pieces = []
        for polygon in polygons:
            vals = [evaluate(line, p) for p in polygon]
            if min(vals) < 0 < max(vals):
                pieces.extend(clip(polygon, line, sign) for sign in (-1, 1))
            else:
                pieces.append(polygon)
        polygons = pieces
    points = set()
    for polygon in polygons:
        points.update(polygon)
        points.add(tuple(sum(coords) / len(coords) for coords in zip(*polygon)))
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            points.add(tuple((a + b) / 2 for a, b in zip(p, q)))
    representatives = {}
    for point in sorted(points):
        values = [evaluate(line, point) for line in lines]
        signature = tuple((v > 0) - (v < 0) for v in values)
        representatives[signature] = point
    return representatives.values()


def exclude_remaining_weights(fiber):
    forms = shear_fiber(fiber)
    force_valuation_relation(forms)
    others = [j for j in range(33) if j not in CENTRAL]
    for r, mu in strata():
        scale, wt = weights(2 * r - 1, r, mu)
        initials = []
        for row, initial in initial_rows(forms, 2 * r - 1, r, mu):
            assert (scale * ORDERS[row] + wt).min() <= 2 * scale
            initials.append(initial)
        equations = np.array(initials)
        for space, _ in geometric_cover(equations, 33, nonzero=(0,)):
            all_units_possible = all(space[j].any() for j in CENTRAL)
            if all_units_possible:
                assert mu < 1 and not space[others].any()
