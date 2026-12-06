"""Compute finite fibers or linear families of tangential differences on support 1345."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_component_support import independent_equations, integral_basis
from small_denominator_bound import echelon
from octic_cover_slices import cubic_forms
from octic_dyadic_model import substitute
from octic_support_grevlex import next_piece


def projection(directions):
    # In each column, delta = L_Y0-L_Y1 and eta = L_Y0-L_Y2, in the order
    # Y1^2, Y0*Y1, Y0^2, X1^2. The first 23 coordinates parametrize delta=eta=0.
    rows = ((11, 12, 13, 15), (18, 19, 20, 22), (25, 26, 27, 28))
    reduced = [j for j in range(31) if j not in rows[1]+rows[2]]
    inclusion = np.zeros((31, len(reduced)+len(directions)), dtype=np.int64)
    inclusion[reduced, np.arange(len(reduced))] = 1
    for j, (a, b, c) in enumerate(zip(*rows, strict=True)):
        inclusion[b, reduced.index(a)] = inclusion[c, reduced.index(a)] = 1
        for i, vector in enumerate(directions, len(reduced)):
            inclusion[b, i] = (-vector[j]) % 101
            inclusion[c, i] = (-vector[j+4]) % 101
    return inclusion


def verify(directions, through):
    fields, rows = independent_equations((1, 3, 4, 5))
    basis = integral_basis(rows, 50, 1, prime=101)
    inclusion = projection(directions)
    n = inclusion.shape[1]
    # Verify the zero-based coefficient labels against the actual cubic field list.
    for i, indices in zip((3, 4, 5), ((11, 12, 13, 15), (18, 19, 20, 22), (25, 26, 27, 28))):
        for index, factors in zip(indices, ((4, 4), (3, 4), (3, 3), (1, 1)), strict=True):
            m = np.bincount([i, *factors], minlength=6)
            assert fields[index-1] == (i, tuple(m))
    restricted = substitute(basis, inclusion, 101)
    return graded_dimensions(restricted, n, through)


def graded_dimensions(restricted, n, through):
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory/'rank'], check=True)
        terms, forms = cubic_forms(restricted, n, directory, reverse_lex=True)
        dims = [forms.shape[1]]
        print(f'{n} parameters, degree 3: {dims[0]}', flush=True)
        for degree in range(4, through+1):
            if not dims[-1]:
                break
            terms, forms = next_piece(terms, forms, n, directory)
            dims.append(forms.shape[1])
            print(f'Degree {degree}: {dims[-1]}', flush=True)
    return dims


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--direction', action='append', nargs=8, type=int,
                        help='One integer direction for the two ordered four-vectors. Repeat to span a family.')
    parser.add_argument('--through', choices=range(3, 7), type=int, default=5)
    args = parser.parse_args()
    directions = args.direction or []
    if directions:
        residues = np.asarray([[v % 101 for v in row] for row in directions], dtype=np.int64)
        if len(echelon(residues, prime=101)[1]) != len(directions):
            parser.error('The supplied directions must be independent modulo 101.')
    verify(directions, args.through)
