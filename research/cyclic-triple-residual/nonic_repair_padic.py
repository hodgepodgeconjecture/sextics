"""Ordinary product-relaxed lifts at five, with fixed and variable first-equation class."""
from itertools import chain, combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from nonic_curvature import PRECISION, primitive_rows
from nonic_ordinary import block, rank, single_numerator_bound
from nonic_sparse_corrections import CHARACTER, algebra, explicit_lift, monomial_fields
from octic_equations import accumulate, cross

# The first entry is the coefficient of the distinguished lift. Remaining entries
# are in the order of monomial_fields(4, CHARACTER, remove_euler=True).
AT_INFINITY = [0,2,3,3,0,1,4,1,4,4,0,2,3,3,2,3,1,0,3,3,1,3,1,3,1,1,4,1,3,1,3,0,2,0,3,3,3,4,2,0,3,4,2,1,0,0,4,2,2,2,4,2,3,4,0,2,2,1,4,2]
AFFINE = [1,2,1,0,0,1,4,1,4,4,0,2,3,3,2,4,1,0,0,3,1,3,1,3,4,1,4,1,3,1,3,0,2,4,4,0,3,4,2,0,3,4,2,4,4,3,4,2,2,2,4,2,3,4,0,2,2,1,0,1]


def quotient_table(terms, gradient, active, surface=None):
    """Monomial normal forms, retaining the X0-partial on the fixed surface."""
    modulus = 5**PRECISION
    position = {m: i for i, m in enumerate(terms)}
    free = [i for i, m in enumerate(terms) if max(m) < 5]
    extra = 0 if surface is None else surface[1].shape[1]
    initial = np.zeros((len(terms), len(free) + extra), dtype=np.int64)
    initial[free, :len(free)] = np.eye(len(free), dtype=np.int64)
    by_variable = [[] for _ in algebra.units]
    for i, m in enumerate(terms):
        j = next((k for k in active if m[k] >= 5), None)
        if j is not None:
            shift = list(m)
            shift[j] -= 5
            by_variable[j].append((i, tuple(shift)))
    blocks = []
    for j, rows in enumerate(by_variable):
        if not rows:
            continue
        diagonal = tuple(5*x for x in algebra.units[j])
        inverse = pow(gradient[j][diagonal], -1, modulus)
        for term, coefficient in gradient[j].items():
            if term != diagonal:
                assert coefficient % 5 == 0
                blocks.append(([i for i, m in rows], [position[algebra.add(m, term)] for i, m in rows],
                               -inverse*coefficient % modulus))
        if j == 0 and surface is not None:
            index, table = surface
            for i, m in rows:
                if m in index:
                    initial[i, -extra:] = inverse*table[index[m]] % modulus
    result = initial
    for _ in range(PRECISION):
        updated = initial.copy()
        for dest, src, coefficient in blocks:
            updated[dest] += coefficient*result[src] % modulus
        result = updated % modulus
    return position, result


def ordinary_table(terms):
    out = algebra.add_weight(algebra.add_weight(CHARACTER, CHARACTER), algebra.weight(algebra.source))
    surface_weight = algebra.add_weight(out, algebra.weight(algebra.units[0]))
    surface_terms = [m for m in algebra.monomials(13)
                     if m[0] == m[5] == 0 and algebra.weight(m) == surface_weight]
    basis = [m for m in surface_terms if max(m) < 5]
    assert basis == [(0, 3, 3, 3, 4, 0), (0, 3, 3, 4, 3, 0)]
    restricted = [{m: v for m, v in f.items() if m[0] == m[5] == 0} for f in algebra.gradient]
    surface = quotient_table(surface_terms, restricted, (1, 2, 3, 4))
    return quotient_table(terms, algebra.gradient, range(6), surface)


def primitive_quadrics(columns, homogeneous):
    pairs = list(combinations_with_replacement(range(60), 2))
    entries = columns.copy()
    if homogeneous:
        entries[:, :60] = 0
    reduced, loss = primitive_rows(entries)
    assert loss == 3
    forms = np.zeros((len(reduced), 60, 60), dtype=np.int64)
    for k, (i, j) in enumerate(pairs):
        forms[:, i, j] = forms[:, j, i] = reduced[:, k]
    return forms


def main(directory):
    fields = monomial_fields(4, CHARACTER, remove_euler=True)
    terms, multiples, koszul, grad = block(CHARACTER, algebra.polynomial)
    d, n = explicit_lift()
    ds = [d] + [algebra.shifted(grad[i], m) for i, m in fields]
    ns = [n] + [[{algebra.add(algebra.source, m): 7} if j == i else {} for j in range(6)] for i, m in fields]
    modulus = 5**PRECISION
    position, dual = ordinary_table(terms)
    assert dual.shape == (2290, 23)
    def project(polynomial):
        return sum((int(v % modulus)*dual[position[m]] % modulus for m, v in polynomial.items()),
                   start=np.zeros(23, dtype=np.int64)) % modulus
    # Verify all fixed-class nuisance columns, including the distinguished denominator.
    for polynomial in chain(multiples, (cross(v, k) for v in ds for k in koszul)):
        assert not project(polynomial).any()
    columns = []
    for i, j in combinations_with_replacement(range(60), 2):
        polynomial = cross(ds[i], ns[j])
        if i != j:
            accumulate(polynomial, cross(ds[j], ns[i]))
        projection = project(polynomial)
        columns.append(projection if i == j else projection*pow(2, -1, modulus) % modulus)
    table = np.stack(columns, axis=1)
    subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                    '-o', directory/'rank'], check=True)
    for values in (AT_INFINITY, AFFINE):
        vector = np.array(values, dtype=np.int64)
        forms = primitive_quadrics(table, homogeneous=values[0] == 0)
        assert not (vector @ forms @ vector % 5).any()
        assert len(algebra.echelon(2*(forms @ vector)[:, 1:], prime=5)[1]) == 23
        corrected, numerator = {}, [{} for _ in range(6)]
        for coefficient, den, field in zip(values, ds, ns, strict=True):
            accumulate(corrected, den, coefficient)
            for target, source in zip(numerator, field):
                accumulate(target, source, coefficient)
        cap = single_numerator_bound(CHARACTER, multiples, koszul)
        coeff = multiples + [cross(corrected, k) for k in koszul]
        ranks = (rank(directory, terms, coeff, 5, cap + 1),
                 rank(directory, terms, [*coeff, cross(corrected, numerator)], 5, cap + 1))
        assert ranks == (cap, cap + 1) == (679, 680)
        print('Distinguished coefficient, smooth Jacobian rank, single-numerator ranks:', values[0], 23, ranks)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
