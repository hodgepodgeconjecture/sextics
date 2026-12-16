"""Exact denominator-only quadrics exclude the varying smooth cubic family over (X0,Y0)."""
from collections import defaultdict
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from nonic_base_denominators import algebra, base_family, write_rows
from nonic_common_field import coefficient_system
from nonic_field_elimination import integer_vector, substitute
from nonic_target_elliptic import cubic_family, necessary_normal_jets
from octic_equations import residual_rows


def denominator_quadrics():
    _, denominators = base_family()
    kernel = necessary_normal_jets(denominators, cubic_family(denominators))
    projection = kernel[:28, :]
    _, pivots = projection.rref()
    n = len(pivots)
    # Coordinates first move the denominator, then change its numerator while holding it fixed.
    embedding = sp.Matrix.hstack(kernel[:, list(pivots)], kernel*sp.Matrix.hstack(*projection.nullspace()))
    assert (n, embedding.cols) == (18, 218)
    equations = chart_equations(embedding)
    assert len(equations) == 1737
    return eliminate_mixed(equations, n, (3600, 1696, 37)), n


def chart_equations(embedding):
    coordinates = [{} for _ in range(embedding.rows)]
    for j in range(embedding.cols):
        for i, value in integer_vector(embedding.col(j)).items():
            coordinates[i][j] = value
    third, fourth, _, _, _ = coefficient_system((0,)*5)
    equations = substitute(third+fourth, coordinates)
    return equations


def rational_quadrics(equations, n, expected):
    columns = defaultdict(dict)
    for i, row in enumerate(equations):
        for key, value in row.items():
            assert key[0] < n
            columns[key][i] = value
    nuisance = []
    for (_, j), column in columns.items():
        if j >= n:
            content = gcd(*column.values())
            nuisance.append({i: v//content for i, v in column.items()})
    pairs = list(combinations_with_replacement(range(n), 2))
    rows, rank = residual_rows([*nuisance, *(columns.get(k, {}) for k in pairs)], len(nuisance))
    assert (len(nuisance), rank, len(rows)) == expected
    return rows


def eliminate_mixed(equations, n, expected):
    rows = rational_quadrics(equations, n, expected)
    # Every row is an integer polynomial consequence obtained over Q before reduction.
    forms = np.array([[v % 101 for v in row] for row in rows], dtype=np.int64)
    forms, pivots = algebra.echelon(forms, True)
    assert len(pivots) == len(rows)
    print(f'Exact nuisance rank {expected[1]}; {len(pivots)} independent rational quadrics at 101.', flush=True)
    return forms[:len(pivots)]


def quartic_dual(quadrics, n, path, binary):
    pairs = list(combinations_with_replacement(range(n), 2))
    terms = list(combinations_with_replacement(range(n), 4))
    index = {m: i for i, m in enumerate(terms)}
    def multiples():
        for h in pairs:
            positions = np.array([index[tuple(sorted(h+t))] for t in pairs])
            for q in quadrics:
                active = np.flatnonzero(q)
                yield positions[active], q[active]
    data, dual = path/'rows', path/'dual'
    write_rows(data, len(terms), multiples())
    rank = int(subprocess.check_output([binary, data, dual], text=True))
    count = len(terms)-rank
    space = np.fromfile(dual, dtype=np.uint8).reshape(count, len(terms)).T.astype(np.int64)
    return terms, space


def quintic_test(quadrics, n, path, binary):
    terms, space = quartic_dual(quadrics, n, path, binary)
    index = {m: i for i, m in enumerate(terms)}
    count = space.shape[1]
    assert (len(terms), count) == (5985, 324)
    data = path/'rows'
    # Each restriction of a degree-five annihilator along one coordinate is in
    # the known quartic dual. All splittings of the same monomial must agree.
    def compatibility():
        for m in combinations_with_replacement(range(n), 5):
            i = m[0]
            left = space[index[m[1:]]]
            u = np.flatnonzero(left)
            for k in range(1, len(m)):
                j = m[k]
                if j == m[k-1]:
                    continue
                right = space[index[m[:k]+m[k+1:]]]
                v = np.flatnonzero(right)
                if len(u)+len(v):
                    yield np.r_[i*count+u, j*count+v], np.r_[left[u], (-right[v]) % 101]
    width = n*count
    write_rows(data, width, compatibility())
    assert int(subprocess.check_output([binary, data], text=True)) == width == 5832
    print('Degree-four dual dimension 324; quintic compatibility rank 5832 of 5832.', flush=True)


if __name__ == '__main__':
    quadrics, width = denominator_quadrics()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        quintic_test(quadrics, width, path, binary)
