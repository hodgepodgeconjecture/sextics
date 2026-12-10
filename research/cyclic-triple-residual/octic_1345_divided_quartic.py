"""Exclude the entire h > 1/2 branch by a divided quartic on z = sqrt(2)*u."""
import base64
from itertools import combinations_with_replacement
import json
from pathlib import Path
import zlib

import numpy as np

from octic_1345_dyadic_directions import chart, digits


def verify(model, degrees, *, zero_t=False):
    if zero_t:
        n, count, order = 30, 66, 2
        filename = 'octic-1345-zero-t-divided-quartic.json'
    else:
        n, count, order = 31, 64, 5
        filename = 'octic-1345-divided-quartic.json'
    witness = json.loads(Path(__file__).with_name(filename).read_text())
    pairs = list(combinations_with_replacement(range(n), 2))
    terms = list(combinations_with_replacement(range(n), 4))
    assert model.shape == (count, len(pairs))
    where = {m: j for j, m in enumerate(terms)}
    raw = zlib.decompress(base64.b64decode(witness['weights'], validate=True))
    coefficients = np.frombuffer(raw, dtype=np.uint8).astype(np.int64)
    assert witness['rows'] == len(coefficients) == len(pairs)*len(model)
    assert coefficients.max() < 64 and np.count_nonzero(coefficients) == witness['nonzero']
    assert witness['divisionOrder'] == order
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
    assert not (total[0] % (1 << ((order+1)//2))).any()
    assert not (total[1] % (1 << (order//2))).any()
    quartic = total[order % 2]//(1 << (order//2)) % 2
    assert quartic[where[(3,)*4]] == 1
    # Deleting coordinate 4 at t=0 shifts the original normal labels by one.
    mixed = (9, 13, 19) if zero_t else (10, 14, 20)
    assert sum(int(quartic[where[m]]) for m in combinations_with_replacement(mixed, 4)) % 2
    if zero_t:
        assert quartic[where[(21,)*4]] == 1
    print(f'All {len(terms)} coefficients are divisible by rho^{order}. '
          'The divided quartic is one at e3 and at the mixed normal.', flush=True)
    if zero_t:
        print('At t=0 it is also one at the single remaining normal (original e22).', flush=True)
    return quartic


if __name__ == '__main__':
    model, _, degrees = chart()
    verify(model, degrees)
