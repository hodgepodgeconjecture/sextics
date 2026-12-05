"""Verify the two geometric first directions at the binary residue with mask 573520."""
from functools import lru_cache
from itertools import combinations

import numpy as np

from nonic_binary_macaulay import monomials
from nonic_binary_polynomial_rows import RowReduction, divide, multiply, remainder, restrict_quadrics
from nonic_local_curve import centered_jets, cylinder_rows, initial_rows
from nonic_local_series import filtered_relations
from nonic_three_factor_lifts import echelon, force_squares, kernel, matmul, restrict


def parameter_jets(generators, point, directions, patch):
    independent, anchors = echelon(directions.T)
    assert len(anchors) == 2
    anchor = np.flatnonzero(point)[0]
    axes = [i for i in range(len(point)) if i != anchor]
    parameter = axes[anchors[patch]]
    base = np.insert(independent[patch], anchor, 0)
    rows, terms = cylinder_rows(generators, point, parameter, [base], 2, 11)
    pivots = initial_rows(rows, 2, 11, len(terms))
    assert len(pivots) == len(rows) and all(11-h >= 2 for h, _ in pivots)

    # The second first-direction coordinate is the exact ratio u of two
    # physical displacements. The other coordinates measure displacement
    # from the moving point with leading vector base + u*line.
    other = [i for i in axes if i != parameter]
    line = np.insert(independent[1-patch], anchor, 0)[other]
    drop = np.flatnonzero(line)[0]
    free = [j for j in range(len(other)) if j != drop]
    normal = {j: i+2 for i, j in enumerate(free)}
    n = len(free)+2
    jets = [m for d in range(3) for m in monomials(n, d)]
    position = {m: i for i, m in enumerate(jets)}

    @lru_cache(None)
    def translate(t, w, term):
        out = {}
        for count in range(1+min(2-t-w, len(term))):
            for selected in combinations(range(len(term)), count):
                if any(term[j] not in normal for j in selected):
                    continue
                if any(not line[term[j]] for j in range(len(term)) if j not in selected):
                    continue
                monomial = (0,)*t+(1,)*w+tuple(normal[term[j]] for j in selected)
                col = position[monomial]
                out[col] = out.get(col, 0) ^ (1 << (len(term)-count))
        return [(col, v) for col, v in out.items() if v]

    jacobian, quadratic = [], []
    mask = (1 << len(terms))-1
    for h, row in pivots:
        values = [0]*len(jets)
        for t in range(3):
            block = row[h+t]
            for w in range(3-t):
                bits = block & mask
                block >>= len(terms)
                while bits:
                    lowest = bits & -bits
                    bits ^= lowest
                    for i, poly in translate(t, w, terms[lowest.bit_length()-1]):
                        values[i] ^= poly
        assert not values[0]
        jacobian.append(values[1:n+1])
        quadratic.append(values[n+1:])
    return jacobian, quadratic


def generic_test(jacobian, quadratic):
    n = len(jacobian[0])
    reduction = RowReduction()
    tangent = reduction.kernel(jacobian, n)
    k = len(tangent[0])
    assert k == 10
    restricted = restrict_quadrics(quadratic, tangent)
    rows, pivots = reduction.reduce([a+b for a, b in zip(jacobian, restricted)], backwards=False)
    equations = [row[n:] for row, p in zip(rows, pivots) if p >= n]
    for expected in (1, 0):
        terms = monomials(k, 2)
        mixed = [i for i, (a, b) in enumerate(terms) if a != b]
        pure = [i for i, (a, b) in enumerate(terms) if a == b]
        reordered = [[row[i] for i in mixed+pure] for row in equations]
        rows, pivots = reduction.reduce(reordered, backwards=False)
        laws = [row[len(mixed):] for row, p in zip(rows, pivots) if p >= len(mixed)]
        # Substitute u=v^2. The square roots of the pure-square coefficients
        # a_i(v^2) are exactly a_i(v); this covers the geometric residue field.
        change = reduction.kernel(laws, k)
        k = len(change[0])
        assert k == expected
        if k:
            equations = restrict_quadrics([[multiply(x, x) for x in row] for row in equations], change)
    for poly in reduction.inverted:
        assert poly
        for prime in (2, 3, 7):  # u, u+1, u^2+u+1
            while not remainder(poly, prime):
                poly = divide(poly, prime)
        assert poly == 1


def exceptional_test(jacobian, quadratic, prime):
    n = len(jacobian[0])
    reduction = RowReduction(prime)
    rows, pivots = reduction.reduce([a+b for a, b in zip(jacobian, quadratic)], n, backwards=False)
    # Retain identities that cancel the polynomial Jacobian before evaluating
    # at the exceptional point. The exact ratio may have a ramified correction.
    tail = rows[len(pivots):]
    assert all(not any(row[:n]) for row in tail)
    laws = np.array([[remainder(x, prime) for x in row[n:]] for row in tail], dtype=np.uint8)
    jac = np.array([[remainder(x, prime) for x in row] for row in jacobian], dtype=np.uint8)
    tangent = kernel(jac)
    directions = force_squares(restrict(laws, tangent), tangent.shape[1])
    assert matmul(tangent, directions).shape[1] == 0


def pencil_test(generators, point, directions, tangent_directions):
    ordinary = parameter_jets(generators, point, directions, 0)
    generic_test(*ordinary)
    exceptional_test(*ordinary, 7)
    reciprocal = parameter_jets(generators, point, directions, 1)
    exceptional_test(*reciprocal, 2)
    print('Binary point 573520: the projective first-direction ratios reduce to zero or one.', flush=True)
    independent, anchors = echelon(directions.T)
    anchor = np.flatnonzero(point)[0]
    parameter = [i for i in range(len(point)) if i != anchor][anchors[0]]
    for ratio, dimension in ((0, 1), (1, 2)):
        curve = np.insert(independent[0] ^ (ratio*independent[1]), anchor, 0)
        equations = centered_jets(generators, point, parameter, [curve], 2, 6, bits=8)
        tangent = tangent_directions(equations, 25)
        assert tangent.shape == (25, dimension)
        sixth = filtered_relations(equations, tangent, 6)
        assert np.array_equal(sixth[-1], np.eye(sixth.shape[1], dtype=np.uint8)[-1])
    print('Binary point 573520: both remaining directions require ramification index at least seven.', flush=True)
