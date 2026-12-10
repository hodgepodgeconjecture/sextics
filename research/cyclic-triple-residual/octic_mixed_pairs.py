"""Exclude the full invariant cover images of dimensions ten and eleven."""
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_cover_slices import cubic_forms, modular_quadrics, next_forms, normal_forms, subspaces
from octic_dyadic_model import substitute

PRIME = 101


def kernel(matrix, directory):
    def rows():
        for row in matrix:
            indices = np.flatnonzero(row)
            yield indices, row[indices]
    return normal_forms(rows(), matrix.shape[1], directory)


def eliminate_cubes(quadrics, n, directory):
    while True:
        monomials, forms = cubic_forms(quadrics, n, directory)
        index = {m: i for i, m in enumerate(monomials)}
        keep = [j for j in range(n) if forms[index[(j, j, j)]].any()]
        print(f'  {n} parameters, cubic quotient {forms.shape[1]}, {n-len(keep)} zero cubes.')
        if len(keep) == n or not forms.shape[1]:
            return monomials, forms, n
        pairs = {m: i for i, m in enumerate(combinations_with_replacement(range(n), 2))}
        quadrics = quadrics[:, [pairs[m] for m in combinations_with_replacement(keep, 2)]]
        n = len(keep)


def finish(quadrics, n, directory):
    monomials, forms, n = eliminate_cubes(quadrics, n, directory)
    for degree in (4, 5):
        if not forms.shape[1]:
            break
        monomials, forms = next_forms(monomials, forms, n, directory)
        print(f'  Degree {degree} quotient {forms.shape[1]}.')
    assert forms.shape[1] == 0


def open_chart(quadrics, n, directory):
    """On t != 0 divide all cubics of the form t*q, then all quadrics of the form t*l."""
    pairs = list(combinations_with_replacement(range(n), 2))
    monomials, forms = cubic_forms(quadrics, n, directory)
    index = {m: i for i, m in enumerate(monomials)}
    images = forms[[index[(0,) + pair] for pair in pairs]]
    colon = kernel(images.T, directory).T.astype(np.int64)
    # The first n coefficients correspond to t*s_j. Cancel the others.
    combinations = kernel(colon[:, n:].T, directory)
    linear = combinations.T.astype(np.int64) @ colon[:, :n] % PRIME
    basis = kernel(linear, directory)
    assert colon.shape[0] == 144 and basis.shape == (26, 24)
    assert basis[0].any()
    return substitute(colon, basis.astype(np.int64), PRIME), basis.shape[1]


def verify():
    pairs = {(2, 5), (1, 5), (1, 2)}
    completed = set()
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        for kind, pair, blocks in subspaces(max_pair_dimension=11):
            if kind != 'component pair' or pair not in pairs:
                continue
            n = len(blocks[0])
            print(f'Component pair {pair}, {n} homogeneous parameters.', flush=True)
            quadrics = modular_quadrics(blocks, directory)
            if pair == (1, 2):
                open_quadrics, count = open_chart(quadrics, n, directory)
                finish(open_quadrics, count, directory)
                # On t=0 all terms containing the first variable disappear.
                finish(quadrics[:, n:], n-1, directory)
            else:
                finish(quadrics, n, directory)
            completed.add(pair)
    assert completed == pairs


if __name__ == '__main__':
    verify()
