"""Exclude the entire h > 1/2 branch by a divided quartic on z = sqrt(2)*u."""
import base64
from itertools import combinations_with_replacement
import json
from pathlib import Path
import zlib

import numpy as np

from octic_1345_dyadic_directions import chart, digits


def verify(model, degrees):
    witness = json.loads(Path(__file__).with_name('octic-1345-divided-quartic.json').read_text())
    pairs = list(combinations_with_replacement(range(31), 2))
    terms = list(combinations_with_replacement(range(31), 4))
    where = {m: j for j, m in enumerate(terms)}
    raw = zlib.decompress(base64.b64decode(witness['weights'], validate=True))
    coefficients = np.frombuffer(raw, dtype=np.uint8).astype(np.int64)
    assert witness['rows'] == len(coefficients) == len(pairs)*len(model) == 31744
    assert coefficients.max() < 64 and np.count_nonzero(coefficients) == witness['nonzero']
    assert witness['divisionOrder'] == 5
    coefficients = coefficients.reshape(len(pairs), len(model))
    # Arithmetic modulo rho^6 = 8 with rho^2 = 2. Each coefficient is a+b*rho.
    u, v = coefficients % 8, coefficients // 8
    layers = digits(model, degrees, 1, 2, 6).astype(np.int64)
    real = layers[:, 0] + 2*layers[:, 2] + 4*layers[:, 4]
    odd = layers[:, 1] + 2*layers[:, 3] + 4*layers[:, 5]
    re = u @ real + 2*(v @ odd)
    im = u @ odd + v @ real
    total = np.zeros((2, len(terms)), dtype=np.int64)
    for m, real_row, odd_row in zip(pairs, re, im, strict=True):
        cols = [where[tuple(sorted(m+p))] for p in pairs]
        total[0, cols] += real_row
        total[1, cols] += odd_row
    assert len(terms) == 46376 and not (total[0] % 8).any() and not (total[1] % 4).any()
    quartic = total[1]//4 % 2
    assert quartic[where[(3,)*4]] == 1
    print(f'All {len(terms)} coefficients are divisible by rho^5. The divided quartic is one at e3.')
    return quartic


if __name__ == '__main__':
    model, _, degrees = chart()
    verify(model, degrees)
