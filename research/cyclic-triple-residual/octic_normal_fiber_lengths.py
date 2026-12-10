"""Hilbert functions of transverse special fibers of the section's primitive quartic model."""
import numpy as np

from octic_global_quartics import quartic_basis
from octic_quartic_jets import quadratic_and_cubic


def fiber_equations(center, layers):
    equations = []
    for rows, terms in layers:
        use = [i for i, term in enumerate(terms) if all(j == center or j >= 3 for j in term)]
        normal = [tuple(j - 3 for j in terms[i] if j >= 3) for i in use]
        for row in rows[:, use] % 2:
            polynomial = [normal[i] for i in np.flatnonzero(row)]
            if polynomial:
                assert () not in polynomial
                equations.append(polynomial)
    return equations


def apply(columns, bits):
    result = 0
    while bits:
        bit = bits & -bits
        result ^= columns[bit.bit_length() - 1]
        bits ^= bit
    return result


def jet_lengths(equations, expected):
    variables = 32
    dimensions = [1]
    maps = [None]
    for degree, predicted in enumerate(expected[1:], 1):
        old = dimensions[-1]
        width = 1 + variables * old
        pivots = {}

        def insert(bits):
            while bits:
                pivot = bits.bit_length() - 1
                if pivot not in pivots:
                    pivots[pivot] = bits
                    return
                bits ^= pivots[pivot]

        if degree > 1:
            for i in range(variables):
                for j in range(i):
                    # z_i (z_j b) = z_j (z_i b) for the previous basis vectors b.
                    for mi, mj in zip(maps[-1][i], maps[-1][j], strict=True):
                        insert((mj << (1 + i * old)) ^ (mi << (1 + j * old)))

        cache = {}
        def evaluate(term, level):
            if not term:
                return 1
            key = term, level
            if key not in cache:
                cache[key] = apply(maps[level][term[0]], evaluate(term[1:], level - 1))
            return cache[key]

        for polynomial in equations:
            relation = 0
            for term in polynomial:
                if len(term) <= degree:
                    relation ^= evaluate(term[1:], degree - 1) << (1 + term[0] * old)
            insert(relation)
        free = {j: i for i, j in enumerate(k for k in range(width) if k not in pivots)}
        assert len(free) == predicted and free[0] == 0
        dimensions.append(len(free))
        print('order', degree, 'dimension', len(free), flush=True)
        if len(free) == old:
            break
        quotient = []
        for j in range(width):
            if j in pivots:
                quotient.append(apply(quotient, pivots[j] ^ (1 << j)))
            else:
                quotient.append(1 << free[j])
        maps.append([quotient[1 + j * old:1 + (j + 1) * old] for j in range(variables)])
    assert dimensions == expected and dimensions[-1] == dimensions[-2]


if __name__ == '__main__':
    data = quartic_basis()
    digits = np.stack([(data.forms >> i) % 2 for i in range(8)])
    (_, pairs), (cubics, triples) = quadratic_and_cubic(digits, 1, 6, 3, n=35)
    layers = [(data.forms, pairs), (cubics[0], triples), (np.stack(list(data.divided.values())), data.terms)]
    for center, expected in [(0, [1, 19, 141, 555, 1270, 1855, 2052, 2071, 2071]),
                             (2, [1, 16, 106, 380, 828, 1204, 1348, 1371, 1373, 1373])]:
        print('Transverse fiber at center coordinate', center, flush=True)
        jet_lengths(fiber_equations(center, layers), expected)
