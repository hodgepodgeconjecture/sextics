"""Test invariant octic cover-coefficient subspaces with all 14 kernel corrections."""
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from nonic_base_denominators import write_rows
from octic_cover_coefficient import cover_slice
from nonic_global_test import F, cover, remainder
from octic_equations import ordinary_blocks, ordinary_columns, residual_rows
from octic_source_lift import algebra, axes, load_lift
from low_degree_corrections import monomial_fields


def subspaces(max_pair_dimension=9):
    kernel_ds, kernel_ns, syzygies, multiples = cover_slice()
    grad = algebra.jacobian_columns(14, algebra.weight(algebra.source))
    kernel_dim = len(grad) - len(algebra.echelon(algebra.basis_matrix(grad), prime=101)[1])
    columns = [{(i, m): v for i, entry in enumerate(k) for m, v in entry.items()} for k in syzygies]
    assert len(algebra.echelon(algebra.basis_matrix(columns), prime=101)[1]) == kernel_dim == 162
    denominator, numerator, _ = load_lift()
    sextic, _, _ = cover(F)
    for gauged in (True, False):
        fields = monomial_fields(3, (0, 0, 0), remove_euler=gauged)
        ds, ns, _, _ = ordinary_blocks(fields, denominator, numerator)
        coeffs = [remainder(sp.Poly.from_dict(d, axes).as_expr(), sextic)[1] for d in ds[1:]]
        terms = sorted(set().union(*(set(coeff.as_dict()) for coeff in coeffs)))
        matrix = sp.Matrix([[c.coeff_monomial(m) for c in coeffs] for m in terms])
        if gauged:
            pivots = matrix.rref()[1]
            assert len(pivots) == 21
            groups = [('triple', i//3, pivots[i:i+3]) for i in range(0, 21, 3)]
        else:
            choices = [('component', j, [k for k, (i, _) in enumerate(fields) if i == j]) for j in range(6)]
            pair_dims = {}
            for pair in combinations(range(6), 2):
                indices = [k for k, (i, _) in enumerate(fields) if i in pair]
                pair_dims[pair] = matrix[:, indices].rank()
                if pair_dims[pair] <= max_pair_dimension:
                    choices.append(('component pair', pair, indices))
            assert min(pair_dims.values()) == 9
            assert [pair for pair, d in pair_dims.items() if d == 9] == [(0, 2), (0, 5)]
            assert [pair for pair, d in pair_dims.items() if d == 10] == [(2, 5)]
            # Include the mixed family containing the coprime Fermat seed.
            mixed = [k for k, (i, m) in enumerate(fields) if i in (1, 4) and m[1] == m[4] == 0]
            choices.append(('mixed Fermat', (1, 4), mixed))
            groups = [(kind, j, [indices[a] for a in matrix[:, indices].rref()[1]])
                      for kind, j, indices in choices]
        for kind, j, group in groups:
            blocks = (kernel_ds + [ds[k+1] for k in group], kernel_ns + [ns[k+1] for k in group],
                      syzygies, multiples)
            yield kind, j, blocks


def normal_forms(rows, width, directory, *, max_width=10000):
    """Dual kernel columns give each monomial's coordinates in the quotient basis."""
    assert width <= max_width <= 32768
    matrix = directory / 'rows'
    dual = directory / 'dual'
    write_rows(matrix, width, rows)
    rank = int(subprocess.check_output([directory / 'rank', matrix, dual], text=True))
    return np.fromfile(dual, dtype=np.uint8).reshape(width-rank, width).T.copy()


def modular_quadrics(blocks, directory):
    nuisance, quadratic = ordinary_columns(blocks)
    exact, rational_rank = residual_rows(nuisance + quadratic, len(nuisance))
    terms = sorted(set().union(*nuisance, *quadratic))
    index = {m: j for j, m in enumerate(terms)}

    def sparse(column):
        pairs = [(index[m], v % 101) for m, v in column.items() if v % 101]
        return (np.array([i for i, _ in pairs], dtype=np.int64),
                np.array([v for _, v in pairs], dtype=np.int64))

    dual = normal_forms((sparse(column) for column in nuisance), len(terms), directory)
    assert len(terms) - dual.shape[1] == rational_rank
    projections = []
    for q in quadratic:
        indices, values = sparse(q)
        projections.append(values @ dual[indices] % 101)
    rows = np.asarray(projections).T
    # Check the independently projected finite-field system against the integral equations.
    integral = np.array([[v % 101 for v in row] for row in exact], dtype=np.int64)
    rank = len(algebra.echelon(rows)[1])
    assert len(algebra.echelon(integral)[1]) == len(algebra.echelon(np.vstack((integral, rows)))[1]) == rank
    return rows


def cubic_forms(quadrics, n, directory, *, reverse_lex=False):
    pairs = list(combinations_with_replacement(range(n), 2))
    monomials = list(combinations_with_replacement(range(n), 3))
    if reverse_lex:
        monomials.sort(key=lambda m: m[::-1])
    index = {m: i for i, m in enumerate(monomials)}
    reduced, pivots = algebra.echelon(quadrics, prime=101)

    def rows():
        for k in range(n):
            shifts = np.array([index[tuple(sorted((k,) + m))] for m in pairs])
            for row in reduced[:len(pivots)]:
                active = np.flatnonzero(row)
                yield shifts[active], row[active]

    return monomials, normal_forms(rows(), len(monomials), directory)


def next_forms(monomials, forms, n, directory):
    """Multiply the preceding relations by all variables and equate overlapping reductions."""
    old = {m: j for j, m in enumerate(monomials)}
    new = list(combinations_with_replacement(range(n), len(monomials[0])+1))
    index = {m: j for j, m in enumerate(new)}
    splits = [[(k, old[m[:i] + m[i+1:]]) for i, k in enumerate(m) if i == 0 or k != m[i-1]]
              for m in new]
    free = len(monomials)-1 - np.argmax(forms[::-1] != 0, axis=0)
    assert np.array_equal(forms[free], np.eye(len(free)))
    independent = set(free)
    candidates = np.array([j for j, choices in enumerate(splits)
                           if all(a in independent for _, a in choices)], dtype=int)
    if not len(candidates):
        return new, np.zeros((len(new), 0), dtype=np.uint8)
    products = np.array([[index[tuple(sorted((k,) + monomials[a]))] for a in free] for k in range(n)])
    # Every dot product below is a sum of at most max(widths) products of residues <= 100.
    # All intermediate integers are exactly representable in binary64.
    assert max(len(free), len(candidates))*100**2 < 2**53
    reduced = np.zeros((len(new), len(candidates)), dtype=np.float64)
    reduced[candidates, np.arange(len(candidates))] = 1
    supports = [np.flatnonzero(row) for row in forms]
    coefficients = [row[cols].astype(np.float64) for row, cols in zip(forms, supports)]

    def relations():
        for i in reversed(range(len(new))):
            first = True
            for k, a in splits[i]:
                if a in independent:
                    continue
                value = coefficients[a] @ reduced[products[k, supports[a]]]
                if first:
                    reduced[i] = value % 101
                    first = False
                else:
                    diff = np.asarray(value-reduced[i], dtype=np.int64) % 101
                    active = np.flatnonzero(diff)
                    if len(active):
                        yield active, diff[active]

    change = normal_forms(relations(), len(candidates), directory)
    result = np.asarray(reduced @ change.astype(np.float64), dtype=np.int64) % 101
    return new, result.astype(np.uint8)


def verify():
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        for kind, j, blocks in subspaces():
            quadrics = modular_quadrics(blocks, directory)
            n = len(blocks[0])
            monomials, forms = cubic_forms(quadrics, n, directory)
            dimensions = [forms.shape[1]]
            for degree in range(4, 7):
                if not dimensions[-1]:
                    break
                monomials, forms = next_forms(monomials, forms, n, directory)
                dimensions.append(forms.shape[1])
            assert dimensions[-1] == 0, (kind, j, dimensions)
            print(f'{kind} {j}, {n} parameters, quotient dimensions from degree three: {dimensions}', flush=True)


if __name__ == '__main__':
    verify()
