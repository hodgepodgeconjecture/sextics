"""Restrict the dyadic center of the finite octic section to two geometric points."""
import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import sympy as sp

from octic_dyadic_model import geometric_cover, integral_model, linear_kernel, special_plane, substitute
from octic_plane_residues import CENTERS, CUBIC_INDEX, N, PAIRS, SHIFT, TRIPLES, pullback, quartic_conditions
from octic_projection_line import divided_cubics, leading_system, normal_degree, scaled_model

QUARTICS = list(combinations_with_replacement(range(N), 4))


def unit_chart(basis, unit):
    """Set one nonzero center coordinate equal to one on a binary covering space."""
    line = basis[unit:unit + 1]
    axis = np.eye(basis.shape[1], dtype=np.int64)[:, np.flatnonzero(line[0])[0]]
    chart = basis @ np.column_stack((axis, linear_kernel(line))) % 2
    variables = sp.symbols(f'x:{chart.shape[1] - 1}')
    coordinates = [int(r[0]) + sum(x for x, b in zip(variables, r[1:]) if b) for r in chart]
    return chart, variables, coordinates


def check_line(forms, cubics, stage, critical, zero):
    """Restrict leading equations to a residue line only after cancelling coefficients on the full plane."""
    quadrics = leading_system(forms, normal_degree(PAIRS, CENTERS), critical)
    quartics = quartic_conditions(forms, cubics, critical)
    indices = [i for i in range(N) if i != zero]
    unit = 3 - zero
    inclusion = np.eye(N, dtype=np.int64)[:, indices]
    restricted = substitute(quadrics, inclusion, 2)
    leaves = geometric_cover(restricted, N - 1, nonzero=(indices.index(unit),))
    tested = 0
    for leaf, _ in leaves:
        chart, variables, coordinates = unit_chart(inclusion @ leaf, unit)
        inv, witness = sp.symbols('inverse witness')
        eq = pullback(quadrics, PAIRS, chart, variables) + pullback(*quartics, chart, variables)
        if zero == 1:
            eq.append(1 - inv * coordinates[0])  # b=0, c=1, a nonzero
        order = (inv, *variables)
        ideal = list(sp.groebner(eq, *order, modulus=2, order='grevlex'))
        tested += 1
        if ideal == [1]:
            continue
        assert not (stage == 2 and critical)
        y = list(coordinates[CENTERS:])
        if stage == 1 and critical:
            for j, i in enumerate(SHIFT):
                y[i] -= coordinates[j]
        if stage == 2 and zero == 1:
            y[27] = 0  # Only e_27 may survive.
        if stage == 2 and zero == 2:
            y[30] -= y[11]
            y[11] = 0  # Only e_11 + e_30 may survive.
        for expression in set(y) - {0}:
            assert list(sp.groebner([*ideal, 1 - witness * expression], witness, *order,
                                    modulus=2, order='grevlex')) == [1]
    assert tested
    print(f'Stage {stage}, critical={critical}, center index {zero} vanishes: {tested} charts.')


def check_endpoints(forms, cubics, critical):
    """Keep arbitrary higher center digits when extracting leading normals at the two residues."""
    quadrics = leading_system(forms, normal_degree(PAIRS, CENTERS), critical)
    quartics = quartic_conditions(forms, cubics, critical)
    for unit, direction in ((0, (11, 30)), (2, (27,))):
        point = np.zeros((N, 1 + N - CENTERS), dtype=np.int64)
        point[unit, 0] = 1
        point[CENTERS:, 1:] = np.eye(N - CENTERS, dtype=np.int64)
        leaves = geometric_cover(substitute(quadrics, point, 2), point.shape[1], nonzero=(0,))
        for leaf, _ in leaves:
            chart, variables, coordinates = unit_chart(point @ leaf, unit)
            eq = pullback(quadrics, PAIRS, chart, variables) + pullback(*quartics, chart, variables)
            witness = sp.Symbol('witness')
            normals = coordinates[CENTERS:]
            if critical:
                normals[SHIFT[unit]] -= 1
            normals[0] = 0
            for i in direction[1:]:
                normals[i] -= normals[direction[0]]
            normals[direction[0]] = 0
            for f in set(normals) - {0}:
                assert list(sp.groebner([*eq, 1 - witness * f], witness, *variables,
                                        modulus=2, order='grevlex')) == [1]
        # Both free parameters really occur in this first-stage leading system.
        affine = np.zeros((N, 3), dtype=np.int64)
        affine[unit, 0] = 1
        affine[CENTERS, 1] = 1
        for i in direction:
            affine[CENTERS + i, 2] = 1
        if critical:
            affine[CENTERS + SHIFT[unit], 0] = 1
        variables = sp.symbols('x y')
        assert not pullback(quadrics, PAIRS, affine, variables)
        assert not pullback(*quartics, affine, variables)


def check_jets(forms, cubics):
    """Expand the two displayed integral quartic identities in all 73,815 monomials."""
    witnesses = json.loads(Path(__file__).with_name('octic-residue-quartics.json').read_text())
    index = {term: i for i, term in enumerate(QUARTICS)}
    normal = normal_degree(QUARTICS, CENTERS)
    for line, count in (('b_zero', 375), ('c_zero', 1177)):
        sums = np.zeros((2, len(QUARTICS)), dtype=np.int64)
        groups = witnesses[line]
        assert sum(len(g['rows']) for g in groups) == count
        for group in groups:
            power, multiplier, rows = group['rho_power'], tuple(group['multiplier']), group['rows']
            assert power in (0, 1) and len(multiplier) in (1, 2)
            digits, terms = (forms, PAIRS) if len(multiplier) == 2 else (cubics, TRIPLES)
            assert all(0 <= i < digits.shape[1] for i in rows)
            columns = [index[tuple(sorted(multiplier + t))] for t in terms]
            sums[power:, columns] += digits[:2-power, rows].sum(axis=1, dtype=np.int64)
        assert not np.any(sums[0] % 2)
        # In Z_2[rho], a carry from the constant digit enters at rho^2.
        divided = sums[1] % 2
        assert not divided[normal == 0].any()
        if line == 'b_zero':
            assert not divided[normal == 1].any()
            coefficients = [divided[index[t + (CENTERS + 27,) * 2]]
                            for t in combinations_with_replacement((0, 2), 2)]
            assert coefficients == [1, 0, 0]  # a^2, ac, c^2
        else:
            slopes = [sum(divided[index[t + (CENTERS + i,)]] for i in (11, 30)) % 2
                      for t in combinations_with_replacement((0, 1), 3)]
            assert slopes == [0, 0, 0, 1]  # a^3, a^2 b, ab^2, b^3
    print('Verified the two divided quartic identities in every coefficient.')


def main():
    model = integral_model()
    special_plane(model)
    basis = np.eye(36, dtype=np.int64)[:, [0, 2, 3, *range(4, 36)]]
    plane = substitute(model, basis, 256)
    digits = np.stack([(plane >> i) % 2 for i in range(3)])
    translate = np.eye(N, dtype=np.int64)
    for j, i in enumerate(SHIFT):
        translate[CENTERS + i, j] = 1
    scaled = scaled_model(digits, translate, pairs=PAIRS, centers=CENTERS, expected_rank=34)
    for stage, forms, count in ((1, digits, 13), (2, scaled, 149)):
        cubics = divided_cubics(forms.astype(np.uint8), pairs=PAIRS, index=CUBIC_INDEX,
                                expected_count=count, ramification=stage)
        for zero in (1, 2):
            for critical in (False, True):
                check_line(forms, cubics, stage, critical, zero)
        if stage == 1:
            for critical in (False, True):
                check_endpoints(forms, cubics, critical)
        else:
            check_jets(forms, cubics)
    print('Remaining projective center residues [l_0:l_2:l_3]: [0:0:1] and [1:0:0].')


if __name__ == '__main__':
    main()
