"""Test a common tangential quadratic with specified exceptions and free transverse cubics."""
import argparse
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_cover_slices import cubic_forms
from octic_dyadic_model import integral_basis
from octic_support_grevlex import next_piece
from octic_equations import accumulate, algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_equations


def construction(exception=None, *, x2_y0=False, zero_t=False):
    fields = monomial_fields(3, (0, 0, 0))
    denominator, numerator, _ = load_lift()
    ds, ns, syzygies, multiples = ordinary_blocks(fields, denominator, numerator)
    quadratics = [q for q in algebra.monomials(2) if algebra.weight(q) == (0, 0, 0)]
    assert len(quadratics) == 4
    assert all(m[2] for i, m in fields if i == 2)
    groups = []
    triple = (0, 1, 2)
    exceptions = [] if exception is None else [exception]
    if x2_y0:
        triple, exceptions = (3, 4, 5), [2, 3]
    for q in quadratics:
        groups.append([1 + fields.index((i, algebra.add(q, algebra.units[i]))) for i in triple])
        for i in exceptions:
            groups.append([1 + fields.index((i, algebra.add(q, algebra.units[i])))])
    transverse = [[j] for j, (i, m) in enumerate(fields, 1) if m[i] == 0 and (i != 0 or not x2_y0)]
    assert len(transverse) == (14 if x2_y0 else 15)
    groups.extend(transverse)
    denominators, numerators = ([], []) if zero_t else ([ds[0]], [ns[0]])
    for group in groups:
        d, n = {}, [{} for _ in range(6)]
        for j in group:
            accumulate(d, ds[j])
            for i in range(6):
                accumulate(n[i], ns[j][i])
        denominators.append(d)
        numerators.append(n)
    rows, _ = ordinary_equations((denominators, numerators, syzygies, multiples))
    rows = [[v // g for v in row] for row in rows if (g := gcd(*row))]
    _, pivots = algebra.echelon(np.array([[v % 103 for v in row] for row in rows]).T, prime=103)
    return len(denominators), [rows[j] for j in pivots]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    family = parser.add_mutually_exclusive_group()
    family.add_argument('--exception', type=int, choices=range(6))
    family.add_argument('--x2-y0', action='store_true', help='Use the five-component X2 and Y0 construction.')
    parser.add_argument('--zero-t', action='store_true')
    args = parser.parse_args()
    if args.zero_t and not args.x2_y0:
        parser.error('--zero-t requires --x2-y0')
    n, rows = construction(args.exception, x2_y0=args.x2_y0, zero_t=args.zero_t)
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', directory / 'rank'], check=True)
        quadrics = integral_basis(rows, 50, 1, prime=101)
        terms, forms = cubic_forms(quadrics, n, directory, reverse_lex=True)
        dimensions = [forms.shape[1]]
        print(n, len(quadrics), 'degree 3', dimensions[-1], flush=True)
        for degree in (4, 5, 6):
            if dimensions[-1] == 0:
                break
            terms, forms = next_piece(terms, forms, n, directory)
            dimensions.append(forms.shape[1])
            print(degree, dimensions[-1], flush=True)
        if args.x2_y0:
            expected = (26, 66, [1560, 2730, 0]) if args.zero_t else (27, 63, [1953, 5544, 0])
        else:
            expected = (20, 62, [300, 0]) if args.exception is None else (24, 62, [1112, 841, 0])
        assert (n, len(quadrics), dimensions) == expected
