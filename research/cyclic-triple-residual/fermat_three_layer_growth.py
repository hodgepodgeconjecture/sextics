"""Strict normalized growth for the protected numerator character at Fermat."""
from itertools import product
from math import gcd, prod

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

from small_denominator_bound import polynomial, source, weight

DIRECTIONS = tuple(tuple(map(int, word)) for word in (
    '000033', '000303', '013110', '020013', '020103', '040200', '103011',
    '103101', '110031', '130011', '200112', '303000', '310110', '400101',
))


def edges(left, right, moves):
    index = {b:j for j, b in enumerate(right)}
    result = np.zeros((len(left), len(right)), dtype=bool)
    for i, a in enumerate(left):
        for e in moves:
            b = tuple(x+y for x, y in zip(a, e, strict=True))
            if b in index:
                result[i, index[b]] = True
    return result


def check_transport(graph):
    n, m = graph.shape
    assert gcd(n, m) == 1
    capacities = np.zeros((n+m+2, n+m+2), np.int32)
    capacities[0, 1:n+1] = m
    capacities[n+1:-1, -1] = n
    capacities[1:n+1, n+1:-1] = (n*m)*graph
    result = maximum_flow(csr_matrix(capacities), 0, n+m+1)
    flow = result.flow.toarray()[1:n+1, n+1:-1]
    assert (flow >= 0).all() and not flow[~graph].any()
    assert (flow.sum(axis=1) == m).all() and (flow.sum(axis=0) == n).all()
    return int(flow.sum())


def check_row_factors(layers, prime):
    """Evaluate the ungrouped Fermat entry formula, including boundary exits."""
    sign = 1 if prime % 6 == 1 else -1
    inv = pow(6, -1, prime)
    factors = {}
    for a, e in product(range(5), repeat=2):
        q, b = divmod(a+prime*e, 6)
        factor = prod((b+1+6*i) % prime for i in range(q))*pow(inv, q, prime) % prime
        factors[a, e] = (b, factor)
    for basis in layers:
        for a, e in product(basis, DIRECTIONS):
            residues, factors_here = zip(*(factors[x, y] for x, y in zip(a, e, strict=True)))
            expected = tuple(x+sign*y for x, y in zip(a, e, strict=True))
            exists = all(0 <= i <= 4 for i in expected)
            survives = max(residues) <= 4 and prod(factors_here) % prime != 0
            assert exists == survives and (not exists or residues == expected)


def verify():
    box = list(product(range(5), repeat=6))
    layers = [[a for a in box if sum(a) == d and weight(a) == weight(source)] for d in (6, 12, 18)]
    assert list(map(len, layers)) == [41, 119, 26] and source in layers[0]
    assert all(sum(e) == 6 and weight(e) == (0, 0, 0) for e in DIRECTIONS)
    pure = {tuple(6*int(i == j) for i in range(6)) for j in range(6)}
    fixed = set(polynomial)-pure
    assert len(fixed) == 6 and fixed <= set(DIRECTIONS)
    assert all(polynomial[m] == 7 for m in pure)
    first, second = (edges(a, b, DIRECTIONS) for a, b in zip(layers, layers[1:]))
    assert first.any(axis=0).all() and second.any(axis=1).all()
    graph = first @ second
    flow = check_transport(graph)
    assert flow == 1066
    print('Fermat layers 41, 119, 26; two-step edges', graph.sum(), 'transport', flow)
    for prime in (101, 103):
        check_row_factors(layers, prime)
        print('Verified Fermat row factors at', prime)
    first, second = (edges(a, b, fixed) for a, b in zip(layers, layers[1:]))
    print('With just the fixed six directions, missing middle inputs/outputs:',
          (~first.any(axis=0)).sum(), (~second.any(axis=1)).sum())


if __name__ == '__main__':
    verify()
