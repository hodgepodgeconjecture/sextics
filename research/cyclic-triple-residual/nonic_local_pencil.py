"""Verify the two geometric first directions at the binary residue with mask 573520."""
from functools import lru_cache, reduce
from itertools import combinations
from operator import xor

import numpy as np

from nonic_binary_macaulay import monomials
from nonic_binary_polynomial_rows import RowReduction, divide, multiply, remainder, restrict_quadrics
from nonic_local_curve import centered_jets, cylinder_rows, initial_rows
from nonic_local_series import filtered_relations
from nonic_local_seventh import zero_ratio_seventh
from nonic_three_factor_lifts import echelon, force_squares, kernel, matmul, restrict


def parameter_jets(generators, point, directions, patch, exponent=2, cutoff=11):
    independent, anchors = echelon(directions.T)
    assert len(anchors) == 2
    anchor = np.flatnonzero(point)[0]
    axes = [i for i in range(len(point)) if i != anchor]
    parameter = axes[anchors[patch]]
    base = np.insert(independent[patch], anchor, 0)
    rows, terms = cylinder_rows(generators, point, parameter, [base], exponent, cutoff)
    pivots = initial_rows(rows, exponent, cutoff, len(terms))
    assert len(pivots) == len(rows) and all(cutoff-h >= 2 for h, _ in pivots)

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


def generic_test(jacobian, quadratic, dimensions):
    n = len(jacobian[0])
    reduction = RowReduction()
    tangent = reduction.kernel(jacobian, n)
    parameters = tangent[:2]
    k = len(tangent[0])
    assert k == 10
    restricted = restrict_quadrics(quadratic, tangent)
    rows, pivots = reduction.reduce([a+b for a, b in zip(jacobian, restricted)], backwards=False)
    equations = [row[n:] for row, p in zip(rows, pivots) if p >= n]
    for expected in dimensions:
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
        parameters = [[reduce(xor, (multiply(multiply(a, a), b) for a, b in zip(row, col)), 0)
                       for col in zip(*change)] for row in parameters]
        if k:
            equations = restrict_quadrics([[multiply(x, x) for x in row] for row in equations], change)
    for poly in reduction.inverted:
        assert poly
        for prime in (2, 3, 7):  # u, u+1, u^2+u+1
            while not remainder(poly, prime):
                poly = divide(poly, prime)
        assert poly == 1
    return parameters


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
    return matmul(tangent, directions)


def pencil_test(generators, point, directions, tangent_directions):
    ordinary = parameter_jets(generators, point, directions, 0)
    generic_test(*ordinary, (1, 0))
    assert exceptional_test(*ordinary, 7).shape[1] == 0
    reciprocal = parameter_jets(generators, point, directions, 1)
    assert exceptional_test(*reciprocal, 2).shape[1] == 0
    print('Binary point 573520: the projective first-direction ratios reduce to zero or one.', flush=True)
    independent, anchors = echelon(directions.T)
    anchor = np.flatnonzero(point)[0]
    parameter = [i for i in range(len(point)) if i != anchor][anchors[0]]
    for ratio, dimension in ((0, 1), (1, 2)):
        curve = np.insert(independent[0] ^ (ratio*independent[1]), anchor, 0)
        equations = centered_jets(generators, point, parameter, [curve], 2, 7, bits=8)
        tangent = tangent_directions(equations, 25)
        assert tangent.shape == (25, dimension)
        sixth = filtered_relations(equations, tangent, 6)
        assert np.array_equal(sixth[-1], np.eye(sixth.shape[1], dtype=np.uint8)[-1])
        if ratio == 0:
            zero_ratio_seventh(equations, tangent[:, 0])
        else:
            seventh = filtered_relations(equations, tangent, 7)
            assert np.array_equal(seventh[-1], np.eye(seventh.shape[1], dtype=np.uint8)[-1])
    print('Binary point 573520: both remaining directions require ramification index at least eight.', flush=True)


def index_seven_pencil(generators, point, directions):
    ordinary = parameter_jets(generators, point, directions, 0, exponent=6, cutoff=23)
    parameters = generic_test(*ordinary, (4, 3))
    assert parameters[0] == [0, 0, 0]
    for prime in (2, 7):
        assert not exceptional_test(*ordinary, prime)[0].any()
    reciprocal = parameter_jets(generators, point, directions, 1, exponent=6, cutoff=23)
    assert not exceptional_test(*reciprocal, 2)[0].any()
    # At the sole remaining ratio, t and w would both have valuation 1/7.
    independent, anchors = echelon(directions.T)
    anchor = np.flatnonzero(point)[0]
    parameter = [i for i in range(len(point)) if i != anchor][anchors[0]]
    curve = np.insert(independent[0] ^ independent[1], anchor, 0)
    equations = centered_jets(generators, point, parameter, [curve], 6, 5, bits=4)
    jac = np.array([[r.get((i,), 0) for i in range(25)] for _, r in equations], dtype=np.uint8)
    tangent = kernel(jac)
    quadrics = filtered_relations(equations, tangent, 2)
    leading = matmul(tangent, force_squares(quadrics[:, :-1], tangent.shape[1]))
    assert leading.shape == (25, 5) and np.max(leading) == 1
    fifth = filtered_relations(equations, leading, 5)
    terms = monomials(leading.shape[1], 5)
    product = np.zeros(len(terms)+1, dtype=np.uint8)
    for i in np.flatnonzero(leading[0]):
        for j in np.flatnonzero(leading[1]):
            product[terms.index(tuple(sorted((i, i, i, i, j))))] ^= 1
    assert product.any()
    assert len(echelon(np.vstack((fifth, product)))[1]) == len(fifth)
    print('Binary point 4902984: index seven is impossible, so every lift needs index at least eight.', flush=True)
