"""Test equality in the index-seven bound on the ratio-zero chart above mask 573520."""
from functools import lru_cache
from math import comb

import numpy as np

from nonic_local_curve import divided_jets, initial_rows
from nonic_local_series import filtered_relations
from nonic_three_factor_lifts import echelon, force_squares, kernel, matmul


def second_chart(equations, direction):
    # In the preceding chart, s is coordinate 6. Both 6 and 20 have leading
    # coefficient one and every other leading coefficient vanishes.
    axis, other = np.flatnonzero(direction)
    assert (axis, other) == (6, 20)
    cutoff, exponent = 7, 6
    terms = {}

    @lru_cache(maxsize=32768)
    def translate(term):
        # x_axis=s, x_other=s*(1+Y_other), x_i=s*Y_i at all remaining axes.
        repeated = term.count(other)
        normal = tuple(i-int(i > axis) for i in term if i not in (axis, other))
        entries = []
        for j in range(repeated+1):
            m = tuple(sorted(normal+(other-1,)*j))
            col = terms.setdefault(m, len(terms))
            entries.append((col, comb(repeated, j)))
        return entries

    packed_rows = []
    unit = terms.setdefault((), 0)
    for tag, poly in equations:
        entries = []
        if tag:
            # Write the preceding chart relation as 2-t^2*w, using 2=s^6*v.
            assert poly == {(0, 0, 1): 1}
            entries.append((exponent, unit, 1))
        for term, coefficient in poly.items():
            assert coefficient == 1
            h = len(term)
            if h > cutoff:
                continue
            for col, value in translate(term):
                signed = -value if tag else value
                for j in range(1+(cutoff-h)//exponent):
                    if (signed >> j) & 1:
                        entries.append((h+j*exponent, col, j))
        packed_rows.append(entries)

    stride = len(terms)
    rows = []
    for entries in packed_rows:
        row = [0]*(cutoff+1)
        for h, col, power in entries:
            bit = 1 << (power*stride+col)
            while h <= cutoff:
                if not row[h] & bit:
                    row[h] |= bit
                    break
                row[h] ^= bit
                bit <<= stride
                h += exponent
        rows.append(row)
    pivots = initial_rows(rows, exponent, cutoff, stride)
    assert len(pivots) == len(rows)
    return pivots, list(terms), exponent, cutoff


def zero_ratio_seventh(equations, direction):
    pivots, terms, exponent, cutoff = second_chart(equations, direction)

    def jets(degree):
        usable = [(h, row) for h, row in pivots if cutoff-h >= degree]
        return divided_jets(usable, terms, exponent, cutoff, degree)

    n = len(direction)+1
    quadratic = jets(2)
    jac = np.array([[r.get((i,), 0) for i in range(n)] for _, r in quadratic], dtype=np.uint8)
    tangent = kernel(jac)
    forms = filtered_relations(quadratic, tangent, 2)
    # s itself has valuation <1/6, so the leading vector satisfies these quadrics.
    directions = matmul(tangent, force_squares(forms[:, :-1], tangent.shape[1]))
    basis, pivots_in_basis = echelon(directions.T)
    assert pivots_in_basis == [0, 1]
    # The two independent leading coordinates are s and v=2/s^6.
    quartic = filtered_relations(jets(4), basis.T, 4)
    assert np.array_equal(quartic, np.eye(6, dtype=np.uint8)[[1, 5]])
