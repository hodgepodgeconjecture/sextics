"""Test complex invariant octics from cubic fields with specified active components."""
import argparse
import json
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from low_degree_corrections import monomial_fields
from nonic_binary_macaulay import restriction
from octic_cover_slices import cubic_forms, next_forms
from octic_dyadic_model import (binary_echelon, geometric_cover, integral_basis, integral_model,
                               lattice_change, linear_kernel, polar_matrices, row_basis, solve_linear,
                               special_plane, substitute)
from octic_equations import ordinary_blocks, ordinary_equations
from octic_source_lift import algebra, load_lift


def special_field():
    special_plane(integral_model())
    change, order = lattice_change()
    columns = change[:, order[:4]] % 2
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    where = {f: j+1 for j, f in enumerate(fields)}
    quadratics = [m for m in algebra.monomials(2) if algebra.weight(m) == (0, 0, 0)]
    expected = np.zeros((36, len(quadratics)), dtype=np.int64)
    for j, m in enumerate(quadratics):
        for i in range(3):
            expected[where[i, algebra.add(m, algebra.units[i])], j] = 1
    assert expected.shape == (36, 4) and np.array_equal(columns, expected)
    assert len(row_basis(columns.T)) == 4
    print('Reduced cubic vector field is Q times the Euler field on the three X coordinates, with Q nonzero.')
    return columns


def independent_equations(group):
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in group]
    return fields, independent_rows(fields, 103)


def independent_rows(fields, prime):
    denominator, numerator, _ = load_lift()
    exact, _ = ordinary_equations(ordinary_blocks(fields, denominator, numerator))
    primitive = [[v // content for v in row] for row in exact if (content := gcd(*row))]
    residues = np.asarray([[v % prime for v in row] for row in primitive], dtype=np.int64)
    _, pivots = algebra.echelon(residues.T, prime=prime)
    return [primitive[j] for j in pivots]


def support_test(group, through, directory):
    fields, rows = independent_equations(group)
    return graded_pieces(fields, rows, through, directory, str(group))


def tangency_test(component, through, directory):
    fields = [(i, m) for i, m in monomial_fields(3, (0, 0, 0), remove_euler=True)
              if m[i] or i == component]
    return graded_pieces(fields, independent_rows(fields, 107), through, directory,
                         f'Tangency except possibly at coordinate {component}')


def graded_pieces(fields, rows, through, directory, label):
    n = 1 + len(fields)
    quadrics = integral_basis(rows, 50, 1, prime=101)
    monomials, quotient = cubic_forms(quadrics, n, directory)
    dimensions = [quotient.shape[1]]
    print(f'{label}: {n} parameters, {len(quadrics)} independent quadrics, cubic quotient {dimensions[0]}',
          flush=True)
    for degree in range(4, through+1):
        if not dimensions[-1]:
            break
        monomials, quotient = next_forms(monomials, quotient, n, directory)
        dimensions.append(quotient.shape[1])
        print(f'Degree {degree}: {dimensions[-1]}', flush=True)
    return dimensions


def four_component_point(plane):
    """Locate support 0123 on the original dyadic residue plane."""
    fields, rows = independent_equations((0, 1, 2, 3))
    gauge = monomial_fields(3, (0, 0, 0), remove_euler=True)
    positions = [0, *[1+gauge.index(f) for f in fields]]
    B = np.eye(36, dtype=np.int64)[:, positions]
    n = B.shape[1]
    # Integral preimages of the four special directions within this component slice.
    K = linear_kernel(np.column_stack((B, plane)))[:n]
    V = row_basis(K.T).T
    assert V.shape == (n, 4)
    _, pivots = binary_echelon(V.T)
    rest = sorted(set(range(n))-set(pivots))
    W = np.column_stack((V, 2*np.eye(n, dtype=np.int64)[:, rest]))
    model = integral_basis(rows, 300, 30)
    model = integral_basis(substitute(model, W, 2**30), 30, 26)
    spaces = geometric_cover(model % 2, n)
    assert len(spaces) == 1
    lines, _ = spaces[0]
    image = row_basis((B @ W @ lines).T)
    assert lines.shape[1] == len(image) == 2
    assert np.array_equal(image, row_basis(plane[:, 2:].T))
    assert np.array_equal((B @ W @ lines) % 2, plane[:, 2:])
    quartic = verify_divided_quartic(model, lines)
    point = lines[:, 1]
    assert np.flatnonzero(point).tolist() == [3]
    print('0123: the only possible projective residue quadratic is X1^2.')
    return model, point, quartic


def verify_divided_quartic(model, line):
    n = line.shape[0]
    pairs = list(combinations_with_replacement(range(n), 2))
    terms = list(combinations_with_replacement(range(n), 4))
    index = {m: i for i, m in enumerate(terms)}
    witness = json.loads(Path(__file__).with_name('octic-0123-divided-quartic.json').read_text())
    count = len(pairs)*len(model)
    assert count == witness['multiples'] == 23868
    bits = np.unpackbits(np.frombuffer(bytes.fromhex(witness['maskHex']), dtype=np.uint8), bitorder='little')
    assert len(bits) == 8*((count+7)//8) and not bits[count:].any()
    selected = bits[:count].astype(np.int64).reshape(len(pairs), len(model))
    assert selected.sum() == witness['selected'] == 8635
    # Retain the divided quartic modulo sixteen for the local length test.
    sums = selected @ (model % 32)
    total = np.zeros(len(terms), dtype=np.int64)
    for multiplier, row in zip(pairs, sums, strict=True):
        columns = [index[tuple(sorted(multiplier + m))] for m in pairs]
        total[columns] += row
    assert not (total % 2).any()
    restricted = (total // 2 % 2) @ restriction(line, 4) % 2
    assert restricted.tolist() == [1, 0, 0, 0, 0]
    return dict(zip(terms, (total // 2) % 16, strict=True))


def first_lifts(model, point, quartic):
    n = len(point)
    rest = np.arange(n) != 3
    J = polar_matrices(model, n) @ point
    constant = substitute(model, point[:, None], 8)[:, 0]
    assert not (constant % 2).any()
    left = linear_kernel(J[:, rest].T).T
    v, K = solve_linear(J[:, rest], constant // 2)
    assert K.shape == (25, 8)
    digits = np.zeros((n, 1+K.shape[1]), dtype=np.int64)
    digits[rest] = np.column_stack((v, K))
    defect = constant + 2*(J @ digits[:, 0])
    assert not (defect % 4).any() and not ((J @ digits[:, 1:]) % 2).any()
    equations = substitute(model, digits, 2)
    equations[:, 0] += defect // 4
    equations[:, 1:digits.shape[1]] += (J @ digits[:, 1:]) // 2
    projected = left @ equations % 2
    assert len(row_basis(projected)) == 25
    assert not geometric_cover(projected, 9, nonzero=(0,))
    print('0123: every lift with all differences from the normalized point divisible by two fails.')
    ramified_second_order(model, quartic, point, J, constant, rest)


def ramified_second_order(model, quartic, point, J, constant, rest):
    n = len(point)
    pairs = list(combinations_with_replacement(range(n), 2))
    triples = list(combinations_with_replacement(np.flatnonzero(rest), 3))
    # Expand the extra quartic about e_3 with coordinate 3 fixed to one.
    constant = np.append(constant, quartic[(3,)*4])
    J = np.vstack((J, [quartic[tuple(sorted((3, 3, 3, i)))] for i in range(n)]))
    J[:, 3] = 0
    second = np.vstack((model, [quartic[tuple(sorted((3, 3)+pair))] for pair in pairs]))
    assert not (constant % 2).any()
    left = linear_kernel(J[:, rest].T).T
    kernel = np.zeros((n, 7), dtype=np.int64)
    kernel[rest] = linear_kernel(J[:, rest])
    digits = np.column_stack((np.zeros(n, dtype=np.int64), kernel))
    initial = left @ substitute(second, digits, 2) % 2
    initial[:, 0] += left @ (constant // 2)
    branches = geometric_cover(initial % 2, 8, nonzero=(0,))
    assert len(branches) == 2

    def particular(rhs):
        result = np.zeros(n, dtype=np.int64)
        result[rest] = solve_linear(J[:, rest], rhs)[0]
        return result

    directions = []
    for basis, residual in branches:
        assert basis.shape == (8, 2) and not residual.any()
        assert basis[0].tolist() == [1, 0] and not (digits @ basis[:, 0] % 2).any()
        d = digits @ basis[:, 1] % 2
        directions.append(tuple(np.flatnonzero(d)))
        v0 = particular(constant // 2)
        v2 = particular(substitute(second, d[:, None], 2)[:, 0])
        polar = polar_matrices(second, n) @ d
        cubic = np.zeros(len(constant), dtype=np.int64)
        cubic[-1] = sum(quartic[tuple(sorted((3,)+m))] * d[m[0]]*d[m[1]]*d[m[2]] for m in triples) % 2
        assert not (J @ d % 2).any() and not (left @ (constant // 2) % 2).any()
        # After dividing by the nonzero leading scalar s, project the order-pi^3
        # equation off the free second digit. Its last two columns act on (1,s^2).
        eliminate = linear_kernel((left @ polar @ kernel % 2).T).T
        terms = np.column_stack((J @ d // 2 + polar @ v0, polar @ v2 + cubic))
        assert row_basis(eliminate @ left @ terms % 2).tolist() == [[1, 0]]
    assert set(directions) == {(2,), (4, 14)}
    print('0123: both nonzero leading directions at absolute ramification index two are impossible.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support', help='Distinct component indices in increasing order, e.g. 0125.')
    parser.add_argument('--transverse', type=int, choices=range(6),
                        help='Allow a transverse cubic term only on this coordinate hyperplane.')
    parser.add_argument('--through', type=int, choices=(3, 4, 5, 6), default=5)
    parser.add_argument('--dyadic-point', action='store_true',
                        help='Replay the dyadic residue point and first lifting tests for support 0123.')
    args = parser.parse_args()
    if args.transverse is not None and (args.support is not None or args.dyadic_point):
        parser.error('--transverse selects a separate field family.')
    if args.dyadic_point:
        if args.support is not None:
            parser.error('--dyadic-point concerns the fixed support 0123.')
        first_lifts(*four_component_point(special_field()))
        return
    if args.support is not None:
        if not args.support or any(s not in '012345' for s in args.support):
            parser.error('Support must contain component indices 0 through 5.')
        group = tuple(map(int, args.support))
        if tuple(sorted(set(group))) != group or len(group) == 6:
            parser.error('Specify a proper subset without repeated indices in increasing order.')
        groups = [group]
    elif args.transverse is not None:
        groups = []
    else:
        first_lifts(*four_component_point(special_field()))
        groups = [(0, 1, 2), (3, 4, 5), (0, 1, 2, 5)]
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        if args.transverse is not None:
            dimensions = tangency_test(args.transverse, args.through, directory)
            expected = [(524, 371, 3, 0), (1084, 987, 15, 0), (516, 371, 3, 0),
                        (875, 635, 14, 0), (1100, 529, 3, 0), (710, 443, 3, 0)]
            assert tuple(dimensions) == expected[args.transverse][:args.through-2]
        for group in groups:
            dimensions = support_test(group, args.through, directory)
            if args.support is None and args.through == 5:
                expected = {(0, 1, 2): [31, 2, 0], (3, 4, 5): [713, 26, 0],
                            (0, 1, 2, 5): [872, 34, 0]}
                assert dimensions == expected[group]


if __name__ == '__main__':
    main()
