"""Try all transverse cubics with one common tangential quadratic on the X triple."""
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


def construction(exception):
    fields = monomial_fields(3, (0, 0, 0))
    denominator, numerator, _ = load_lift()
    ds, ns, syzygies, multiples = ordinary_blocks(fields, denominator, numerator)
    quadratics = [q for q in algebra.monomials(2) if algebra.weight(q) == (0, 0, 0)]
    assert len(quadratics) == 4
    assert all(m[2] for i, m in fields if i == 2)
    groups = []
    for q in quadratics:
        groups.append([1 + fields.index((i, algebra.add(q, algebra.units[i]))) for i in range(3)])
        if exception is not None:
            groups.append([1 + fields.index((exception, algebra.add(q, algebra.units[exception])))])
    normal = [[j] for j, (i, m) in enumerate(fields, 1) if m[i] == 0]
    assert len(normal) == 15
    groups.extend(normal)
    denominators, numerators = [ds[0]], [ns[0]]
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
    return groups, [rows[j] for j in pivots]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exception', type=int, choices=range(6))
    args = parser.parse_args()
    groups, rows = construction(args.exception)
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', directory / 'rank'], check=True)
        n = len(groups) + 1
        quadrics = integral_basis(rows, 50, 1, prime=101)
        terms, forms = cubic_forms(quadrics, n, directory, reverse_lex=True)
        dimensions = [forms.shape[1]]
        for degree in (4, 5):
            if dimensions[-1] == 0:
                break
            terms, forms = next_piece(terms, forms, n, directory)
            dimensions.append(forms.shape[1])
        expected = (20, [300, 0]) if args.exception is None else (24, [1112, 841, 0])
        assert len(quadrics) == 62 and (n, dimensions) == expected
        print(args.exception, n, len(quadrics), dimensions, flush=True)
