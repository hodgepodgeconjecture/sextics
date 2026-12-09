"""Export the finite section on the five-component support omitting X0."""
import argparse
from itertools import combinations_with_replacement, product
import json
from math import gcd, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_cover_slices import cubic_forms
from octic_dyadic_model import integral_basis, lattice_change
from octic_shared_cubic import cubic_consequences
from octic_support_grevlex import product_mod_101
from octic_equations import algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_equations


def shared_cubic(fields, rows):
    n = len(fields) + 1
    assert n in (34, 35)
    terms, consequences, exact = cubic_consequences(fields)
    quadrics = integral_basis(rows, 100, 1, prime=101)
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', directory/'rank'], check=True)
        reference, quotient = cubic_forms(quadrics, n, directory, reverse_lex=True)
    assert terms == reference and quotient.shape == (len(terms), len(terms)-n*len(rows))
    # All variable multiples are independent. The selected cubic
    # therefore raises their rank over Q if it raises their rank at 101.
    _, selected = algebra.echelon(product_mod_101(consequences, quotient).T, prime=101)
    assert len(selected) == 1
    cubic = exact(selected[0])
    assert sum(bool(c) for c in cubic) == {34:1063, 35:1154}[n]
    assert np.any(np.array([c % 101 for c in cubic]) @ quotient % 101)
    return terms, cubic


def finite_section():
    # q1=0 is the unique transverse X0 coefficient. After an Euler change
    # it is exactly the support admitting a representative with V_X0=0.
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    assert fields[0] == (0, (0, 1, 0, 0, 0, 2))
    assert [i for i, (j, m) in enumerate(fields, 1) if j == 0 and not m[0]] == [1]
    change, order = lattice_change()
    model = change[:, order]
    identity = np.eye(36, dtype=np.int64)
    assert np.array_equal(model[3], identity[1])
    assert np.array_equal(model[2] - model[5], identity[0] - identity[3])

    # First impose q1=q3=0. Then q2=1+q5 fixes the unique scale on the
    # section. Term indices below refer to the surviving original q labels.
    keep = [i for i in range(36) if i not in (1, 3)]
    selected = [fields[i-1] for i in keep if i]
    rows, rank = ordinary_equations(ordinary_blocks(selected, *load_lift()[:2]))
    substitution = {i: [i] for i in keep}
    substitution[2] = [None, 5]
    source_pairs = list(combinations_with_replacement(keep, 2))
    check = {i: 3*i-17 for i in keep}
    check[2] = 1 + check[5]
    def affine_row(monomials, coefficients):
        terms = {}
        for mon, coeff in zip(monomials, coefficients, strict=True):
            if coeff:
                for factors in product(*(substitution[i] for i in mon)):
                    key = tuple(sorted(i for i in factors if i is not None))
                    terms[key] = terms.get(key, 0) + coeff
        source_value = sum(coeff*prod(check[i] for i in mon)
                           for mon, coeff in zip(monomials, coefficients, strict=True))
        assert source_value == sum(v*prod(check[i] for i in mon) for mon, v in terms.items())
        content = gcd(*terms.values())
        return [[list(key), v // content] for key, v in sorted(terms.items()) if v]

    output = [affine_row(source_pairs, row) for row in rows]
    free = [i for i in keep if i != 2]
    keys = [(), *((i,) for i in free), *combinations_with_replacement(free, 2)]
    index = {m: j for j, m in enumerate(keys)}
    matrix = np.zeros((len(output), len(keys)), dtype=np.int64)
    for j, row in enumerate(output):
        for key, coeff in row:
            matrix[j, index[tuple(key)]] = coeff % 107
    reduced_rank = len(algebra.echelon(matrix, prime=107)[1])
    assert (len(free), rank, reduced_rank, len(output)) == (33, 1418, 63, 63)
    print(f'{len(free)} affine variables, {rank} nuisance pivots, {reduced_rank} independent equations.')
    terms, cubic = shared_cubic(selected, rows)
    original_terms = [tuple(keep[i] for i in mon) for mon in terms]
    affine_cubic = affine_row(original_terms, cubic)
    assert len(affine_cubic) == 1063
    print(f'One independent shared-numerator cubic, {len(affine_cubic)} affine terms.')
    return {'gauge': 'q1=q3=0, q2=1+q5', 'parameter_order': ['t', *fields],
            'free_parameter_indices': free, 'terms': 'Each pair is [factor indices, integer coefficient].',
            'quadrics': output, 'shared_numerator_cubic': affine_cubic}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    section = finite_section()
    if args.output:
        args.output.write_text(json.dumps(section, separators=(',', ':')) + '\n')
