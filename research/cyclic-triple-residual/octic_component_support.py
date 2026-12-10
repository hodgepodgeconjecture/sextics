"""Test complex invariant octics from cubic fields with specified active components."""
import argparse
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from low_degree_corrections import monomial_fields
from octic_cover_slices import cubic_forms, next_forms
from octic_dyadic_model import integral_basis, integral_model, lattice_change, row_basis, special_plane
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


def support_test(group, through, directory):
    denominator, numerator, _ = load_lift()
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in group]
    n = 1 + len(fields)
    exact, _ = ordinary_equations(ordinary_blocks(fields, denominator, numerator))
    primitive = [[v // content for v in row] for row in exact if (content := gcd(*row))]
    # Independence at 103 suffices for choosing rationally independent equations.
    mod103 = np.asarray([[v % 103 for v in row] for row in primitive], dtype=np.int64)
    _, pivots = algebra.echelon(mod103.T, prime=103)
    quadrics = integral_basis([primitive[j] for j in pivots], 50, 1, prime=101)
    monomials, quotient = cubic_forms(quadrics, n, directory)
    dimensions = [quotient.shape[1]]
    print(f'{group}: {n} parameters, {len(quadrics)} independent quadrics, cubic quotient {dimensions[0]}',
          flush=True)
    for degree in range(4, through+1):
        if not dimensions[-1]:
            break
        monomials, quotient = next_forms(monomials, quotient, n, directory)
        dimensions.append(quotient.shape[1])
        print(f'Degree {degree}: {dimensions[-1]}', flush=True)
    return dimensions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support', help='Distinct component indices in increasing order, e.g. 0125.')
    parser.add_argument('--through', type=int, choices=(3, 4, 5, 6), default=5)
    args = parser.parse_args()
    if args.support is not None:
        if not args.support or any(s not in '012345' for s in args.support):
            parser.error('Support must contain component indices 0 through 5.')
        group = tuple(map(int, args.support))
        if tuple(sorted(set(group))) != group or len(group) == 6:
            parser.error('Specify a proper subset without repeated indices in increasing order.')
        groups = [group]
    else:
        special_field()
        groups = [(0, 1, 2), (3, 4, 5)]
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        for group in groups:
            dimensions = support_test(group, args.through, directory)
            if args.support is None and args.through == 5:
                assert dimensions[-1] == 0


if __name__ == '__main__':
    main()
