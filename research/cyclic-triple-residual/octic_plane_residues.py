"""Any algebraic point of the finite section reduces to l_2 l_3 = 0 at 2."""
from itertools import combinations_with_replacement
from math import prod

import numpy as np
import sympy as sp

from octic_dyadic_model import geometric_cover, integral_model, linear_kernel, row_basis, special_plane, substitute
from octic_equations import load_lift, monomial_fields, ordinary_blocks, ordinary_equations
from small_denominator_bound import echelon
from octic_projection_line import divided_cubics, leading_system, normal_degree, scaled_model

CENTERS = 3
N = 35
PAIRS = list(combinations_with_replacement(range(N), 2))
TRIPLES = list(combinations_with_replacement(range(N), 3))
CUBIC_INDEX = {t: i for i, t in enumerate(TRIPLES)}
SHIFT = (23, 25, 27)


def quartic_conditions(quadrics, cubics, critical):
    """Keep normal degrees 0,1,2 and cancel mixed coefficients across the entire quartic block."""
    terms = [center + normal for j in range(3)
             for center in combinations_with_replacement(range(CENTERS), 4 - j)
             for normal in combinations_with_replacement(range(CENTERS, N), j)]
    indices = {t: i for i, t in enumerate(terms)}
    blocks = []
    for digits, source in ((quadrics, PAIRS), (cubics, TRIPLES)):
        if digits is None:
            continue
        keep = np.flatnonzero(normal_degree(source, CENTERS) <= 2)
        for multiplier in combinations_with_replacement(range(CENTERS), 4 - len(source[0])):
            columns = [indices[tuple(sorted(multiplier + source[i]))] for i in keep]
            block = np.zeros((2, digits.shape[1], len(terms)), dtype=np.uint8)
            block[:, :, columns] = digits[:2, :, keep]
            blocks.append(block)
    forms = leading_system(np.concatenate(blocks, axis=1), normal_degree(terms, CENTERS), critical)
    active = forms.any(axis=0)
    return forms[:, active], [t for t, use in zip(terms, active) if use]


def pullback(forms, terms, basis, variables):
    """Pull back to an affine linear chart over F_2 using parity of each monomial multiplicity."""
    linear = [[()] * int(row[0]) + [(j,) for j, present in enumerate(row[1:]) if present] for row in basis]
    images = []
    for term in terms:
        support = {()}
        for i in term:
            result = set()
            for left in support:
                for right in linear[i]:
                    result.symmetric_difference_update([tuple(sorted(left + right))])
            support = result
        images.append(support)
    monomials = sorted(set().union(*images))
    index = {m: i for i, m in enumerate(monomials)}
    expansion = np.zeros((len(terms), len(monomials)), dtype=np.int64)
    for i, image in enumerate(images):
        for m in image:
            expansion[i, index[m]] = 1
    expressions = [prod(variables[j] for j in m) for m in monomials]
    return [sum(expressions[i] for i in np.flatnonzero(r)) for r in row_basis(forms @ expansion % 2)]


def verify_stage(digits, cubics, stage, critical):
    quadrics = leading_system(digits, normal_degree(PAIRS, CENTERS), critical)
    quartics = quartic_conditions(digits, cubics, critical)
    leaves = geometric_cover(quadrics, N, nonzero=(2,))
    charts = 0
    for basis, _ in leaves:
        # Set c = l_3 = 1. Every point of the claimed open set has this unique normalization.
        c = basis[2:3]
        pivot = np.flatnonzero(c[0])[0]
        axis = np.eye(basis.shape[1], dtype=np.int64)[:, pivot]
        chart = basis @ np.column_stack((axis, linear_kernel(c))) % 2
        if not chart[1].any():
            continue
        variables = sp.symbols(f'x:{chart.shape[1] - 1}')
        coords = [int(r[0]) + sum(v for v, b in zip(variables, r[1:]) if b) for r in chart]
        assert coords[2] == 1
        inv, witness = sp.symbols('inv witness')
        eq = [1 - inv * coords[1]]  # b = l_2 is a unit in the residue field.
        eq.extend(pullback(quadrics, PAIRS, chart, variables))
        eq.extend(pullback(*quartics, chart, variables))
        order = [inv, *variables]
        ideal = list(sp.groebner(eq, *order, modulus=2, order='grevlex'))
        charts += 1
        if ideal == [1]:
            continue
        assert stage == 1 or not critical
        corrections = list(coords[CENTERS:])
        if stage == 1 and critical:
            for j, i in enumerate(SHIFT):
                corrections[i] -= coords[j]
        for f in set(corrections) - {0}:
            assert list(sp.groebner([*ideal, 1 - witness * f], witness, *order,
                                    modulus=2, order='grevlex')) == [1]
    assert charts > 0
    print(f'Stage {stage}, critical={critical}, {charts} charts verified.')


def check_jacobian_slice():
    """Impose q_0=q_3=0 before relaxing the numerator products."""
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    denominator, numerator, _ = load_lift()
    ds, ns, koszul, multiples = ordinary_blocks(fields, denominator, numerator)
    keep = [i for i in range(36) if i not in (0, 3)]
    restricted = ([ds[i] for i in keep], [ns[i] for i in keep], koszul, multiples)
    rows, rank = ordinary_equations(restricted)
    assert rank == 1416 and len(rows) == 65
    mod101 = np.asarray([[v % 101 for v in row] for row in rows], dtype=np.int64)
    assert len(echelon(mod101)[1]) == 65
    print('The Jacobian slice has 65 independent necessary quadrics after specialization.')


def main():
    check_jacobian_slice()
    model = integral_model()
    special_plane(model)
    basis = np.eye(36, dtype=np.int64)[:, [0, 2, 3, *range(4, 36)]]
    plane = substitute(model, basis, 256)
    digits = np.stack([(plane >> i) % 2 for i in range(3)])
    for critical in (False, True):
        verify_stage(digits, None, 1, critical)
    translate = np.eye(N, dtype=np.int64)
    for j, i in enumerate(SHIFT):
        translate[CENTERS + i, j] = 1
    scaled = scaled_model(digits, translate, pairs=PAIRS, centers=CENTERS, expected_rank=34)
    cubics = divided_cubics(scaled.astype(np.uint8), pairs=PAIRS, index=CUBIC_INDEX, expected_count=149)
    for critical in (False, True):
        verify_stage(scaled, cubics, 2, critical)
    print('Every geometric point on l_1=0 has dyadic projective residue satisfying l_2 l_3=0.')


if __name__ == '__main__':
    main()
