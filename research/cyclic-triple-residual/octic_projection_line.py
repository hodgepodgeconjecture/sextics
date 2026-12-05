"""Geometrically exclude all fibers over the center line [b:0:a:b]."""
from itertools import combinations_with_replacement
from math import prod

import numpy as np
import sympy as sp

from octic_complex_fibers import carry, change_variables
from octic_dyadic_model import (
    binary_echelon, geometric_cover, integral_model, linear_kernel, row_basis,
    special_plane, substitute,
)


N = 34  # two center coordinates followed by 32 normals
PAIRS = list(combinations_with_replacement(range(N), 2))
TRIPLES = list(combinations_with_replacement(range(N), 3))
CUBIC_INDEX = {term: j for j, term in enumerate(TRIPLES)}


def normal_degree(terms, centers=2):
    return np.count_nonzero(np.asarray(terms) >= centers, axis=1)


def multiply_quadrics(forms, coordinate, pairs=PAIRS, index=CUBIC_INDEX):
    """Multiply each form by one variable in the full cubic monomial basis."""
    columns = [index[tuple(sorted((*term, coordinate)))] for term in pairs]
    cubics = np.zeros((*forms.shape[:-1], len(index)), dtype=forms.dtype)
    cubics[..., columns] = forms
    return cubics


def center_multiples(forms):
    return np.concatenate([multiply_quadrics(forms, j) for j in (0, 1)], axis=-2)


def leading_system(digits, orders, critical):
    """Cancel normal-linear coefficients identically in both center variables."""
    assert not digits[0][:, orders == 0].any()
    mixed = digits[0][:, orders == 1]
    first = np.zeros_like(digits[0])
    first[:, orders == 1] = mixed
    second = np.zeros_like(first)
    second[:, orders == 2] = digits[0][:, orders == 2]
    if critical:
        second[:, orders == 0] = digits[1][:, orders == 0]
    combined, pivots = binary_echelon(np.column_stack((mixed, second)))
    width = mixed.shape[1]
    rank = sum(j < width for j in pivots)
    return np.vstack((row_basis(first), combined[rank:len(pivots), width:]))


def scaled_model(digits, translation, *, pairs=PAIRS, centers=2, expected_rank=31):
    """Set z = rho (Y(a,b) + u), rho^2 = 2, retaining three rho-digits."""
    order = normal_degree(pairs, centers)
    mixed = digits[0][:, order == 1]
    identity = np.eye(len(mixed), dtype=np.int64)
    echelon, pivots = binary_echelon(np.column_stack((mixed, identity)))
    rank = sum(j < mixed.shape[1] for j in pivots)
    assert rank == expected_rank
    lifted_rows = echelon[:, mixed.shape[1]:]
    transformed = carry(np.stack([lifted_rows @ part for part in digits]), 1)
    result = np.zeros_like(digits)
    for rows, divisor in ((slice(None, rank), 1), (slice(rank, None), 2)):
        for j, part in enumerate(transformed):
            for weight in (0, 1, 2):
                exponent = 2 * j + weight - divisor
                columns = order == weight
                if exponent < 0:
                    assert not part[rows, columns].any()
                elif exponent < len(result):
                    result[exponent][rows, columns] = part[rows, columns]
    return change_variables(result, translation, 2)


def divided_cubics(digits, *, pairs=PAIRS, index=CUBIC_INDEX, expected_count=239, ramification=2):
    """Lift binary relations on all variable multiples and divide by the uniformizer."""
    size = pairs[-1][-1] + 1
    rows = np.stack([multiply_quadrics(digits, j, pairs, index) for j in range(size)], axis=2)
    rows = rows.reshape(len(digits), -1, len(index)).astype(np.uint8)
    pivots = {}
    cubics = []
    for i, packed in enumerate(np.packbits(rows[0], axis=1, bitorder='little')):
        value = int.from_bytes(packed.tobytes(), 'little')
        relation = 1 << i
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value, relation
                break
            old_value, old_relation = pivots[pivot]
            value ^= old_value
            relation ^= old_relation
        if not value:
            indices = []
            while relation:
                bit = relation & -relation
                indices.append(bit.bit_length() - 1)
                relation ^= bit
            # The digit sums fit in int32 for both the line and plane computations.
            lifted = carry(rows[:, indices].sum(axis=1, dtype=np.int32), ramification)
            assert not lifted[0].any()
            cubics.append(lifted[1:])
    assert len(cubics) == expected_count
    return np.stack(cubics, axis=1)


def check_chart(equations, terms, basis, chart, must_be_empty):
    """Normalize the first nonzero center parameter and test its affine ideal."""
    variables = sp.symbols('t:' + str(basis.shape[1] - chart - 1))
    parameters = [0] * chart + [1] + list(variables)
    coordinates = [sum(x for x, b in zip(parameters, row) if b) for row in basis]
    pullback = [prod(coordinates[i] for i in term) for term in terms]
    if not variables:
        valid = not np.any((equations @ np.asarray(pullback, dtype=np.int64)) % 2)
        assert not valid or (not must_be_empty and not any(coordinates[2:]))
        return
    polys = [sp.Poly(f, *variables, modulus=2) for f in pullback]
    monomials = sorted({m for f in polys for m in f.monoms()})
    indices = {m: i for i, m in enumerate(monomials)}
    expansion = np.zeros((len(terms), len(monomials)), dtype=np.int64)
    for i, f in enumerate(polys):
        for m, c in f.terms():
            expansion[i, indices[m]] = int(c) % 2
    rows = row_basis(equations @ expansion % 2)
    restrictions = [sp.Poly.from_dict(
        {m: 1 for m, v in zip(monomials, row) if v}, variables, modulus=2
    ).as_expr() for row in rows]
    ideal = list(sp.groebner(restrictions, *variables, modulus=2, order='grevlex'))
    if ideal == [1]:
        return
    assert not must_be_empty
    inverse = sp.Dummy('inverse')
    for f in set(coordinates[2:]) - {0}:
        assert list(sp.groebner([*ideal, 1 - inverse * f], inverse, *variables,
                                modulus=2, order='grevlex')) == [1]


def check_residuals(quadrics, cubics, critical):
    """Cover by quadrics first, then test every remaining chart with cubics."""
    leaves = geometric_cover(quadrics, N, nonzero=(0, 1), keep=() if critical else (0, 1))
    # Retain the original quadratic conditions on each covering subspace.
    order = normal_degree(TRIPLES)
    columns = order <= 2
    terms = [term for term, keep in zip(TRIPLES, columns) if keep]
    eq = leading_system(cubics[:, :, columns], order[columns], critical)
    eq = row_basis(np.vstack((eq, center_multiples(quadrics)[:, columns])))
    active = eq.any(axis=0)
    eq = eq[:, active]
    terms = [term for term, keep in zip(terms, active) if keep]
    charts = 0
    for basis, _ in leaves:
        # The remaining parameters span the kernel of the center projection.
        _, independent = binary_echelon(basis[:2])
        units = np.eye(basis.shape[1], dtype=np.int64)[:, independent]
        basis = basis @ np.column_stack((units, linear_kernel(basis[:2]))) % 2
        for chart in range(len(independent)):
            check_chart(eq, terms, basis, chart, critical)
            charts += 1
    return len(leaves), charts


def main():
    model = integral_model()
    special_plane(model)
    line = np.zeros((36, N), dtype=np.int64)
    line[2, 0] = line[0, 1] = line[3, 1] = 1
    line[4:, 2:] = np.eye(32, dtype=np.int64)
    restricted = substitute(model, line, 256)
    digits = np.stack([(restricted >> j) % 2 for j in range(3)])
    order = normal_degree(PAIRS)
    fast = leading_system(digits, order, False)
    assert check_residuals(fast, center_multiples(digits[:2]), False) == (1, 2)
    shift = np.eye(N, dtype=np.int64)
    shift[2 + 25, 0] = shift[2 + 23, 1] = shift[2 + 27, 1] = 1
    critical = substitute(leading_system(digits, order, True), shift, 2)
    assert not geometric_cover(critical, N, nonzero=(0, 1), keep=(0, 1))
    print('First stage: two charts exclude smaller valuations; the correction is forced.')

    transformed = scaled_model(digits, shift)
    extra = divided_cubics(transformed.astype(np.uint8))
    cubics = np.concatenate((center_multiples(transformed[:2]), extra), axis=1)
    for critical in (False, True):
        quadrics = leading_system(transformed, order, critical)
        assert check_residuals(quadrics, cubics, critical) == (4, 5)
    print('Second stage: 239 divided cubics exclude both valuation cases on five charts each.')
    print('The projective center line [b:0:a:b] has empty geometric preimage.')


if __name__ == '__main__':
    main()
