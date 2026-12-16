"""Locate the half-weight boundary with a unit center and a nonzero normal."""
from itertools import combinations_with_replacement
from math import prod

import numpy as np
import sympy as sp

from octic_1345_critical_quartics import pullback
from octic_1345_dyadic_directions import chart, digits, geometric_cover, leading_multiples
from octic_1345_index_independent import check_zero_chart


def graph_test(model, degrees, quartics, indices, *, allow_line=False):
    matched = (18, 19, 20, 22)
    graph = np.zeros((31, 4), dtype=np.int64)
    for i, j in enumerate(matched):
        graph[[i, j], i] = 1
    assert not list(pullback(quartics, indices, graph)[1])

    leading = digits(model, degrees, 1, 2, 1)[:, 0]
    spaces = geometric_cover(leading, 31, nonzero=range(4))
    checked = 0
    for basis, quadrics in spaces:
        x = sp.symbols(f'x:{basis.shape[1]}')
        coordinates = [sum(t for t, bit in zip(x, row) if bit) for row in basis]
        small, restrictions = pullback(quartics, indices, basis)
        monomials = [prod(x[i] for i in m) for m in small]
        pairs = [a*b for a, b in combinations_with_replacement(x, 2)]
        equations = [sum(t for i, t in enumerate(monomials) if (r >> i) & 1)
                     for r in restrictions]
        equations += [sum(t for t, bit in zip(pairs, q) if bit) for q in quadrics]
        differences = coordinates[4:].copy()
        for i, j in enumerate(matched):
            differences[j-4] += coordinates[i]
        products = {sp.expand(u*f) for u in coordinates[4:] for f in differences if u and f}
        for i, center in enumerate(coordinates[:4]):
            if center == 0:
                continue
            ideal = sp.groebner(equations+coordinates[:i]+[center-1], *x, modulus=2, order='grevlex')
            tests = products
            if allow_line and i == 3:
                # With c0=c1=c2=0 the common rows can leave u22/c3 undetermined.
                tests = {coordinates[j] for j in range(4, 31) if j != 22 and coordinates[j]}
            for polynomial in tests:
                remainder = ideal.reduce(polynomial)[1]
                for _ in range(4):
                    if remainder == 0:
                        break
                    remainder = ideal.reduce(remainder**2)[1]
                assert remainder == 0
            checked += 1
    assert checked == 32
    print('Checked 32 center charts and the polynomial restriction to the graph.', flush=True)


def verify_common():
    model, W, degrees = chart(nonzero_t=False)
    quartics, indices = leading_multiples(model, degrees, 1, 2, 4, 6)
    assert len(quartics) == 29295
    graph_test(model, degrees, quartics, indices, allow_line=True)
    # Deleting coordinate 4 at t=0 shifts original normal 22 to position 21.
    zero_quartic = check_zero_chart(W)
    terms = list(combinations_with_replacement(range(30), 4))
    line = [int(zero_quartic[terms.index((3,)*(4-j)+(21,)*j)]) for j in range(5)]
    assert line == [1, 0, 0, 0, 1]
    print('On the exceptional line at t=0 the witness restricts to (c3+u22)^4. '
          'Every boundary lift lies on the same residue graph.', flush=True)


if __name__ == '__main__':
    verify_common()
