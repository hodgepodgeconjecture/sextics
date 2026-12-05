"""Check successive integral coordinate changes above the first binary residue point."""
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix

from nonic_binary_macaulay import monomials
from nonic_local_series import filtered_relations
from nonic_three_factor_lifts import kernel, matmul


def cylinder_rows(generators, point, parameter, curve, exponent, cutoff, bits=6):
    # x=P(t)+t^k*y, with the anchor fixed and the parameter coordinate equal to t.
    # The other auxiliary variable is w=2/t^exponent.
    assert 1 <= bits <= 8 and cutoff < bits*exponent
    anchor = np.flatnonzero(point)[0]
    free = [i for i in range(len(point)) if i not in (anchor, parameter)]
    terms = [m for d in range(5) for m in monomials(len(free), d)]
    index = {m: i for i, m in enumerate(terms)}
    coordinates = []
    for i in range(len(point)):
        entries = {(h, ()): int(c[i]) for h, c in enumerate([point]+curve) if c[i]}
        if i in free:
            entries[len(curve), (free.index(i),)] = 1
        coordinates.append(entries)

    @lru_cache(None)
    def substitute(term):
        if not term:
            return {(0, ()): 1}
        out = defaultdict(int)
        for (h, m), c in substitute(term[:-1]).items():
            for (j, s), v in coordinates[term[-1]].items():
                if h+j <= cutoff:
                    out[h+j, tuple(sorted(m+s))] += c*v
        return out

    rows = []
    for degree, coefficients in generators:
        images = [substitute(term) for term in monomials(len(point), degree)]
        keys = sorted(set().union(*(set(image) for image in images)))
        positions = {key: i for i, key in enumerate(keys)}
        offsets, columns, values = [0], [], []
        for image in images:
            for key, c in image.items():
                columns.append(positions[key])
                values.append(c % (1 << bits))
            offsets.append(len(columns))
        change = csr_matrix((np.array(values, dtype=np.uint8), columns, offsets),
                            shape=(len(images), len(keys)))
        for row in (coefficients @ change) & ((1 << bits)-1):
            packed = [0]*(cutoff+1)
            for i in np.flatnonzero(row):
                h, m = keys[i]
                for digit in range(1+min(bits-1, (cutoff-h)//exponent)):
                    if (int(row[i]) >> digit) & 1:
                        packed[h+digit*exponent] ^= 1 << (index[m]+digit*len(terms))
            rows.append(packed)
    return rows, terms


def initial_rows(rows, exponent, cutoff, stride):
    # Keep each pivot at its true t-order. When comparing it with a row of
    # higher order, multiply it by the exact power of t that aligns the two.
    pivots = {}
    pending = rows
    for h in range(cutoff+1):
        remaining = []
        for row in pending:
            while row[h]:
                leading = row[h].bit_length()-1
                if leading not in pivots:
                    pivots[leading] = h, row
                    break
                earlier, other = pivots[leading]
                assert earlier <= h
                for j in range(h, cutoff+1):
                    a, b = row[j], other[j-h+earlier]
                    row[j] = a ^ b
                    carry = a & b
                    offset = j+exponent
                    while carry and offset <= cutoff:
                        # At each collided monomial, 1+1=t^exponent*w.
                        carry <<= stride
                        prior = row[offset]
                        row[offset] = prior ^ carry
                        carry &= prior
                        offset += exponent
            else:
                remaining.append(row)
        pending = remaining
        if not pending:
            break
    return list(pivots.values())


def divided_jets(pivots, terms, exponent, cutoff, degree):
    # Each retained monomial has integral coefficient one after dyadic carries.
    # The last equation is the exact relation t^exponent*w = 2.
    equations = []
    for h, row in pivots:
        assert cutoff-h >= degree
        poly = {}
        for order in range(degree+1):
            mask = row[h+order]
            while mask:
                lowest = mask & -mask
                mask ^= lowest
                w, j = divmod(lowest.bit_length()-1, len(terms))
                m = terms[j]
                if order+w+len(m) <= degree:
                    poly[(0,)*order+(1,)*w+tuple(i+2 for i in m)] = 1
        assert () not in poly
        equations.append((0, poly))
    equations.append((1, {(0,)*exponent+(1,): 1}))
    return equations


def centered_jets(generators, point, parameter, curve, exponent, degree, bits=6):
    cutoff = bits*exponent-1
    rows, terms = cylinder_rows(generators, point, parameter, curve, exponent, cutoff, bits)
    pivots = initial_rows(rows, exponent, cutoff, len(terms))
    assert len(pivots) == len(rows)
    return divided_jets(pivots, terms, exponent, cutoff, degree)


def first_binary_test(generators, point, directions, tangent_directions):
    parameter = 4
    anchor = np.flatnonzero(point)[0]
    free = [i for i in range(len(point)) if i not in (anchor, parameter)]
    first = np.insert(directions[:, 0], anchor, 0)
    assert first[parameter] == 1 and np.flatnonzero(first).tolist() == [3, 4]
    curve = [first]
    targets = [[3, 14, 19], [3, 14, 19], [0, 1, 3, 7, 13, 21], None]
    for k, expected in enumerate(targets, 1):
        exponent, degree = (2, 5) if k == 1 else (4, 2)
        equations = centered_jets(generators, point, parameter, curve, exponent, degree)
        span = tangent_directions(equations, 25)
        if k == 1:
            assert span.shape == (25, 1) and span[0, 0] == 1
            assert np.array_equal(filtered_relations(equations, span, degree), [[0, 1]])
        else:
            # v(t)<1/5 implies v(2/t^4)>v(t); w has zero leading coordinate.
            span = matmul(span, kernel(span[1:2]))
        if expected is None:
            assert span.shape[1] == 0
            print('Binary point 1081344 has zero characteristic-zero rank.', flush=True)
            return
        assert span.shape == (25, 1) and span[0, 0] == 1
        coefficient = np.zeros(len(point), dtype=np.uint8)
        coefficient[free] = span[2:, 0]
        assert np.flatnonzero(coefficient).tolist() == expected
        curve.append(coefficient)
