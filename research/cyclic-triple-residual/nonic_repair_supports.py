"""Reconstruct the 21 curvature quadrics and certify every four- and five-field slice."""
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from nonic_sparse_corrections import algebra, quadratic_columns


if __name__ == '__main__':
    matrix, _, fields = quadratic_columns()
    reduced, pivots = algebra.echelon(matrix)
    assert len(pivots) == 21 and fields == 59
    expected = {4: [0, 0, 430835, 24226, 65, 0], 5: [0, 0, 4403748, 600545, 2088, 5]}
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        np.savetxt(path / 'quadrics.txt', reduced[:len(pivots)], fmt='%d')
        binary = path / 'supports'
        subprocess.run(['c++', '-std=c++17', '-O3', Path(__file__).with_suffix('.cpp'), '-o', binary], check=True)
        for size, counts in expected.items():
            output = subprocess.check_output([binary, path / 'quadrics.txt', str(size)], text=True)
            actual = list(map(int, output.split()))
            assert actual == counts and sum(actual) == comb(fields, size)
            print('Fields, total supports, counts in degrees 2 through 5:', size, sum(actual), actual[2:], flush=True)
