"""Couple recovered numerator forms on three denominator coordinates of support 1345."""
import argparse
from collections import defaultdict
from itertools import combinations_with_replacement
import json
from math import comb, gcd, lcm
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from octic_shared_cubic import load_lift, mod101, ordinary_blocks, ordinary_columns, recovered_forms
from octic_shared_cubic import verify as verify_cubic
from octic_cover_slices import cubic_forms
from octic_dyadic_model import substitute
from octic_support_grevlex import next_piece


def verify(output=None):
    fields, quadrics, extra = verify_cubic()
    denominator, numerator, _ = load_lift()
    blocks = ordinary_blocks(fields, denominator, numerator)
    k = len(blocks[2])
    multiples = blocks[3]
    nuisance, base = ordinary_columns(blocks)
    products = nuisance[len(multiples):]
    anchors = (0, 9, 10)
    solved = [recovered_forms(products, multiples, base, k, a)[0] for a in anchors]
    assert [s.rows for s in solved] == [5, 3, 1]
    stacked = sp.Matrix.vstack(*solved)
    kernel = stacked[:, :k].T.nullspace()
    assert len(kernel) == 1
    weights = kernel[0]
    assert not any(weights.T * stacked[:, :k])

    pairs = list(combinations_with_replacement(range(31), 2))
    quartic = defaultdict(int)
    groups = []
    offset = 0
    for anchor, group in zip(anchors, solved, strict=True):
        combination = weights[offset:offset+group.rows, :].T * group[:, k:]
        offset += group.rows
        others = tuple(a for a in anchors if a != anchor)
        groups.append((others, mod101(combination.tolist())))
        for m, v in zip(pairs, combination, strict=True):
            quartic[tuple(sorted(others+m))] += v
    scale = lcm(*(int(sp.denom(v)) for v in quartic.values()))
    integral = {m: int(scale*v) for m, v in quartic.items() if v}
    content = gcd(*integral.values())
    assert len(integral) == 1290 and (content*scale) % 101
    sparse = [(m, v//content) for m, v in sorted(integral.items())]

    # A 24-variable restriction small enough for a complete quartic rank certificate.
    n = 24
    inclusion = np.random.default_rng(101).integers(0, 101, (31, n), dtype=np.int64)
    extra = dict(extra)
    augmented = np.vstack((quadrics, [extra.get(m, 0) % 101 for m in pairs]))
    restricted = substitute(augmented, inclusion, 101)
    small = list(combinations_with_replacement(range(n), 2))
    terms = sorted(combinations_with_replacement(range(n), 4), key=lambda m: m[::-1])
    index = {m: j for j, m in enumerate(terms)}
    columns = [[index[tuple(sorted(a+b))] for b in small] for a in small]
    polynomial = np.zeros(len(terms), dtype=np.int64)
    for (i, j), form in groups:
        quadratic = substitute(form, inclusion, 101)[0]
        for (u, v), cols in zip(small, columns, strict=True):
            coeff = inclusion[i, u]*inclusion[j, v] + (u != v)*inclusion[i, v]*inclusion[j, u]
            polynomial[cols] += (coeff % 101)*quadratic
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        cubic_terms, cubic = cubic_forms(restricted, n, directory, reverse_lex=True)
        reference, quotient = next_piece(cubic_terms, cubic, n, directory)
    assert reference == terms and cubic.shape[1] == 1064
    assert quotient.shape == (17550, 366)
    assert len(terms)-quotient.shape[1] == 64*len(small)-comb(64, 2)
    assert np.any(polynomial @ quotient % 101)
    if output is not None:
        output.write_text(json.dumps({'parameters': ['t', *fields], 'quartic': sparse}) + '\n')
    print('The 1290-term quartic is independent of all quadratic multiples of the strengthened 64 quadrics.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write the primitive integer quartic as JSON.')
    verify(parser.parse_args().output)
