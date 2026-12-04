"""Bound the entire ordinary base-denominator locus without specifying a center."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from nonic_base_denominators import algebra
from nonic_common_field import coefficient_system
from nonic_triple_line_obstruction import triangular_quintic_test
from nonic_varying_cubic_obstruction import eliminate_mixed


def global_quadrics():
    first, second, _, n, _ = coefficient_system((0,)*5)
    equations = first+second
    assert n == 28 and len(equations) == 1842
    check_factored_rows(equations)
    return eliminate_mixed(equations, n, (6468, 1813, 28))


def check_factored_rows(equations):
    # Coordinates 0 through 27 move the denominator; the rest move its numerator.
    factors = {29: {0: -1556473, 15: 2, 26: 2}, 37: {5: -3, 11: 1},
               240: {0: -7875, 8: 1, 14: 1, 19: -1}}
    for field, factor in factors.items():
        row = {(i, field): coefficient for i, coefficient in factor.items()}
        assert row in equations or {k: -v for k, v in row.items()} in equations


def test_plane(quadrics, path, binary):
    a, b = np.triu_indices(28)
    forms = np.zeros((len(quadrics), 28, 28), dtype=np.int64)
    forms[:, a, b] = forms[:, b, a] = quadrics*np.where(a == b, 1, 51) % 101
    plane = np.zeros((28, 17), dtype=np.int64)
    plane[0, 0] = 1
    plane[1:, 1:] = np.random.default_rng(593).integers(-2, 3, (27, 16))
    assert len(algebra.echelon(plane)[1]) == 17
    restricted = plane.T @ forms @ plane % 101
    i, j = np.triu_indices(17)
    coefficients = restricted[:, i, j]*(1+(i != j)) % 101
    triangular_quintic_test(coefficients, 17, path, binary, (939, 2722))
    print('A disjoint projective 16-plane bounds the complex base locus by dimension ten.', flush=True)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        test_plane(global_quadrics(), path, binary)
