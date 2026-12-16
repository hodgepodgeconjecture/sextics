"""Finite complex denominator bound for the common-numerator nonic case with three vanishing factors."""
import numpy as np
import sympy as sp

from nonic_base_denominators import algebra
from nonic_binary_macaulay import full_degree, monomials, projected_consequences, residue_points, restriction
from nonic_common_field import coefficient_system, first_equation_chart
from nonic_dyadic_denominators import binary_echelon, primitive_basis, transform_quadrics
from nonic_eight_strata import branch_chart
from nonic_field_elimination import integer_vector, substitute
from nonic_three_factor_lifts import exclude_near_lifts
from nonic_three_factor_residues import check_residue_field
from nonic_unramified_denominators import bits, linear_kernel, restrict_mod_two, square_restrictions
from nonic_varying_cubic_obstruction import rational_quadrics


# Preorder traversal. An internal node gives the equation combination and its two linear factors.
SPLITS = [(128, 1088, 3536), (64, 512, 128), None, None, (128, 1024, 256),
          None, (19, 253, 123), None, (8, 96, 36), None, None]
# Number of leaf coordinates, linear equation of the disjoint hyperplane, full Macaulay degree.
SECTIONS = [(9, 278, 7), (7, 45, 6), (10, 440, 7), (7, 38, 5), (6, 27, 6), (6, 25, 5)]


def numerator_gate(equations, width, n):
    """Assume the first free numerator coordinate is nonzero and derive v_0=0."""
    change = sp.eye(n)
    for dimension, expected in ((25, 4), (21, 2), (19, 1)):
        assert change.cols == dimension
        embedding = [{j: x for j, x in enumerate(change.row(i)) if x} for i in range(n)]
        embedding.extend({i-n+dimension: 1} for i in range(n, width))
        rows = substitute(equations, embedding)
        linear = [{i: c for (i, _), c in row.items()} for row in rows
                  if all(i < dimension and j == dimension for i, j in row)]
        assert len(linear) == expected
        matrix = sp.Matrix([[row.get(i, 0) for i in range(dimension)] for row in linear])
        change = change * sp.Matrix.hstack(*matrix.nullspace())
        if not any(change[0, :]):
            assert dimension == 19
            return
        cols = [integer_vector(change.col(j)) for j in range(change.cols)]
        change = sp.Matrix(change.rows, change.cols, lambda i, j: cols[j].get(i, 0))
    raise AssertionError('The original denominator scale survived')


def physical_coordinates(chart):
    """Track a rational basis change until the 25 actual denominator forms are independent at 2."""
    family = first_equation_chart((0,)*5)[0]
    forms = [entry[0] for entry in family[:28]]
    monomials = sorted(set().union(*(set(form) for form in forms)))
    original = chart.T.astype(object) @ np.array(
        [[form.get(m, 0) for m in monomials] for form in forms], dtype=object)
    n = len(original)
    rows = original.copy()
    change = np.eye(n, dtype=object)
    levels = [0]*n
    pivots = {}
    for i in range(n):
        while True:
            col = next((j for j, value in enumerate(rows[i]) if value % 2), None)
            if col is None:
                assert any(rows[i])
                rows[i] //= 2
                levels[i] += 1
            elif col not in pivots:
                pivots[col] = i
                break
            else:
                j = pivots[col]
                rows[i] -= rows[j]
                level = max(levels[i], levels[j])
                change[i] = (change[i]*(1 << (level-levels[i]))
                             - change[j]*(1 << (level-levels[j])))
                levels[i] = level
    level = max(levels)
    for i in range(n):
        change[i] *= 1 << (level-levels[i])
    assert np.array_equal(change @ original, (1 << level)*rows)
    assert len(binary_echelon(np.array(rows % 2, dtype=np.uint8))[1]) == n
    return change.T


def split_leaves(quadrics, space, certificates):
    rows, smaller = square_restrictions(quadrics, space.shape[1])
    space = space @ smaller % 2
    node = next(certificates)
    if node is None:
        yield rows, space
        return
    selection, left, right = node
    n = space.shape[1]
    a, b = bits(left, n), bits(right, n)
    i, j = np.triu_indices(n)
    factorization = a[i]*b[j] ^ ((i != j)*a[j]*b[i])
    assert np.array_equal(bits(selection, len(rows)) @ rows % 2, factorization)
    for factor in (a, b):
        kernel = linear_kernel(factor[None, :], n)
        yield from split_leaves(restrict_mod_two(rows, kernel), space @ kernel % 2, certificates)


def sparse_lift_test(basis, points):
    # Allow arbitrary complex entries on all axes seen in any residue, plus
    # any one additional physical axis. Full cubic span modulo 101 certifies
    # the same full rank over Q by an integral maximal minor.
    support = set().union(*(set(np.flatnonzero(point)) for point in points))
    assert len(support) == 10
    pairs = {m: i for i, m in enumerate(monomials(25, 2))}
    terms = monomials(11, 2)
    cubic = {m: i for i, m in enumerate(monomials(11, 3))}
    for extra in sorted(set(range(25))-support):
        axes = sorted(support | {extra})
        cols = [pairs[axes[i], axes[j]] for i, j in terms]
        quadrics = np.array([[row[j] % 101 for j in cols] for row in basis], dtype=np.int64)
        products = np.zeros((11*len(quadrics), len(cubic)), dtype=np.int64)
        for i in range(11):
            dest = [cubic[tuple(sorted((i,)+m))] for m in terms]
            products[i*len(quadrics):(i+1)*len(quadrics), dest] = quadrics
        assert len(algebra.echelon(products, prime=101)[1]) == len(cubic) == 286
    print('All 15 one-coordinate enlargements of the common residue support miss the complex locus.')


def finite_test(basis):
    reduction = np.array([[v % 2 for v in row] for row in basis], dtype=np.uint8)
    quadrics, physical = square_restrictions(reduction, 25)
    assert physical.shape == (25, 12) and len(quadrics) == 9
    cubics = projected_consequences(basis, physical, 3, (690, 698, 700))
    quartics = projected_consequences(basis, physical, 4, (8485, 8659, 8722))
    assert (len(cubics), len(quartics)) == (114, 742)
    certificates = iter(SPLITS)
    leaves = list(split_leaves(quadrics, np.eye(12, dtype=np.uint8), certificates))
    assert len(leaves) == len(SECTIONS) and next(certificates, 'end') == 'end'
    points = set()
    for index, ((eqs, space), (n, mask, degree)) in enumerate(zip(leaves, SECTIONS)):
        assert space.shape[1] == n
        generators = [(2, eqs)] + [(d, binary_echelon(polys @ restriction(space, d) % 2)[0])
                                   for d, polys in ((3, cubics), (4, quartics))]
        normal = bits(mask, n)
        plane = linear_kernel(normal[None, :], n)
        sections = [(d, binary_echelon(rows @ restriction(plane, d) % 2)[0])
                    for d, rows in generators]
        count = full_degree(sections, n-1, degree)
        check_residue_field(generators, plane, normal, degree)
        points.update(residue_points(generators, physical @ space % 2))
        print(f'Leaf {index}: disjoint hyperplane, rank {count} in degree {degree}.', flush=True)
    def mask(part):
        return sum(int(v) << j for j, v in enumerate(part))

    pairs = {(mask(np.array(p) % 2), mask(np.array(p) // 2)) for p in points}
    assert pairs == {(1081344, 0), (573520, 0), (4902984, 0),
                     (1724488, 1724496), (24, 1724496)}
    print('Finite complex denominator locus; exactly five geometric residue points, three binary and two conjugate.')
    sparse_lift_test(basis, points)
    exclude_near_lifts(basis, points)


def main():
    third, fourth, _, n, _ = coefficient_system((0,)*5)
    rows = third+fourth
    embedding, chart, width = branch_chart(7)
    assert n == 28 and chart.shape == (28, 25) and width == 256
    assert embedding[28] == {25: 1} and embedding[0] == {0: 2}
    restricted = substitute(rows, embedding)
    assert len(restricted) == 1837
    numerator_gate(restricted, width, 25)
    print('The original equations force numerator coordinate u_28 to vanish.', flush=True)
    global_quadrics = rational_quadrics(rows, n, (6468, 1813, 28))
    local = primitive_basis(transform_quadrics(global_quadrics, chart))
    basis = primitive_basis(transform_quadrics(local, physical_coordinates(chart)))
    finite_test(basis)


if __name__ == '__main__':
    main()
