"""Finite arithmetic for the two-parameter cyclic relation-space proof."""
from itertools import combinations_with_replacement, product
from math import prod

import numpy as np
import sympy as sp

from cyclic_five_direction_growth import quotient, rank
from small_denominator_bound import add, polynomial, source, weight


MIXED = {m: 1 for m in polynomial if max(m) < 6}
SECOND = {
    tuple(map(int, word[1:])): 1 if word[0] == '+' else -1
    for word in ('+033000', '-000303', '+130101', '+013200', '-020400', '-200112')
}
MOVES = (MIXED, SECOND)


def layers():
    box = [m for m in product(range(5), repeat=6) if weight(m) == weight(source)]
    return [[m for m in box if sum(m) == degree] for degree in (6, 12, 18)]


def shifts(left, right):
    """Rows index input labels. Reduction at Fermat kills exponents above four."""
    index = {b: i for i, b in enumerate(right)}
    maps = []
    for move in MOVES:
        matrix = np.zeros((len(left), len(right)), dtype=np.int64)
        for i, a in enumerate(left):
            for e, coefficient in move.items():
                b = add(a, e)
                if b in index:
                    matrix[i, index[b]] += coefficient
        maps.append(matrix)
    return maps


def check_end_expansion(up, down):
    rng = np.random.default_rng(42)
    witness = np.zeros((1066, 1066), dtype=np.int64)
    for i, j in combinations_with_replacement(range(2), 2):
        composite = up[i] @ down[j]
        assert np.array_equal(composite, up[j] @ down[i])
        witness += np.kron(composite, rng.integers(0, 2, (26, 41)))
    for prime in (101, 109):
        assert rank(witness, prime) == 1066
        print(f'End-layer witness has rank 1066 modulo {prime}.')


def check_middle(up, down):
    # A unit row in the rational row space kills that coordinate of any
    # kernel vector, even after independent nonzero column rescalings.
    tests = [np.vstack(up), np.hstack(down).T]
    assert [sp.Matrix(m).rank() for m in tests] == [81, 52]
    remaining = list(range(119))
    counts = []
    while remaining:
        previous = len(remaining)
        for matrix in tests:
            restricted = sp.Matrix(matrix[:, remaining])
            reduced, pivots = restricted.rref()
            singletons = {j for i, j in enumerate(pivots)
                          if sum(entry != 0 for entry in reduced.row(i)) == 1}
            remaining = [j for i, j in enumerate(remaining) if i not in singletons]
            counts.append(len(remaining))
        assert len(remaining) < previous
    assert counts == [108, 99, 87, 82, 76, 71, 61, 51, 31, 19, 10, 5, 1, 0]
    print('Remaining middle coordinates after alternating rational reductions:', counts)


def check_strips(prime):
    """Compare the unreduced p-th derivative with endpoint gauge ratios."""
    sign = 1 if prime % 6 == 1 else -1
    block = (prime-sign)//6
    inv = pow(6, -1, prime)
    gauge = [1]
    for r in range(4):
        start = r + (2 if sign == 1 else 1)
        factor = prod((start + 6*j)*inv % prime for j in range(block)) % prime
        gauge.append(gauge[-1]*factor % prime)
    assert all(gauge)
    for a, e in product(range(5), range(7)):
        count, b = divmod(a+prime*e, 6)
        factor = prod((b+1+6*j)*inv % prime for j in range(count)) % prime
        expected = a+sign*e
        if not 0 <= expected <= 4:
            assert b == 5 or factor == 0
            continue
        assert b == expected
        assert factor*gauge[min(a, b)] % prime == gauge[max(a, b)]
    print(f'All one-coordinate reductions and endpoint gauges agree modulo {prime}.')


def check_common_denominator(prime):
    other = (0, 0, 3, 0, 3, 0)
    assert other in layers()[0]
    basis, _, _ = quotient(8, (0, 0, 0), prime, fermat=False)
    target, index, normal = quotient(14, weight(source), prime, fermat=False)
    assert len(basis) == 79 and len(target) == 97
    maps = [normal[[index[add(a, m)] for a in basis]] for m in (source, other)]
    assert [rank(matrix, prime) for matrix in maps] == [78, 55]
    assert rank(np.hstack(maps), prime) == 79
    print(f'The joint degree-eight multiplication map has rank 79 modulo {prime}.')


def verify():
    pure = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    assert polynomial == pure | {m: 5 for m in MIXED}
    assert len(MIXED) == len(SECOND) == 6 and MIXED.keys() != SECOND.keys()
    assert all(sum(m) == 6 and weight(m) == (0, 0, 0) for move in MOVES for m in move)
    first, middle, last = layers()
    assert list(map(len, (first, middle, last))) == [41, 119, 26]
    assert source == (3, 0, 0, 3, 0, 0) and source in first
    up = shifts(first, middle)
    down = shifts(middle, last)
    check_middle(up, down)
    for prime in (101, 109):
        check_strips(prime)
        check_common_denominator(prime)
    check_end_expansion(up, down)


if __name__ == '__main__':
    verify()
