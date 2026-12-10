"""Prove that the geometric residue support on a finite leaf is defined over F_4."""
import numpy as np

from nonic_binary_macaulay import monomials, restriction


def apply(matrix, vector):
    result = 0
    while vector:
        lowest = vector & -vector
        result ^= matrix[lowest.bit_length()-1]
        vector ^= lowest
    return result


def remainder(vector, pivots):
    free = 0
    while vector:
        i = vector.bit_length()-1
        if i in pivots:
            vector ^= pivots[i]
        else:
            free |= 1 << i
            vector ^= 1 << i
    return free


def multiplication_tables(generators, plane, normal, degree):
    # H never vanishes on the support. Append a vector on which H=1, then
    # dehomogenize by setting its coordinate to one.
    n, k = plane.shape
    last = np.eye(n, dtype=np.uint8)[:, np.flatnonzero(normal)[0]]
    change = np.column_stack((plane, last))
    terms = [m for d in range(degree+1) for m in monomials(k, d)]
    positions = {m: i for i, m in enumerate(terms)}
    pivots = {}
    for d, rows in generators:
        affine = [tuple(i for i in m if i != k) for m in monomials(n, d)]
        supports = [np.flatnonzero(row) for row in rows @ restriction(change, d) % 2]
        for e in range(degree-d+1):
            for multiplier in monomials(k, e):
                columns = [1 << positions[tuple(sorted(multiplier+m))] for m in affine]
                for support in supports:
                    row = sum(columns[i] for i in support)
                    while row:
                        pivot = row.bit_length()-1
                        if pivot not in pivots:
                            pivots[pivot] = row
                            break
                        row ^= pivots[pivot]
    free = [i for i in range(len(terms)) if i not in pivots]
    assert free and all(len(terms[i]) < degree for i in free)
    indices = {i: j for j, i in enumerate(free)}

    def coordinates(value):
        value = remainder(value, pivots)
        result = 0
        while value:
            lowest = value & -value
            result |= 1 << indices[lowest.bit_length()-1]
            value ^= lowest
        return result

    tables = [[coordinates(1 << positions[tuple(sorted(terms[i]+(j,)))]) for i in free]
              for j in range(k)]
    return tables, coordinates(1)


def check_residue_field(generators, plane, normal, degree):
    tables, unit = multiplication_tables(generators, plane, normal, degree)
    # Every column represents multiplication at each actual point. A truncated
    # reduction can leave noncommuting columns, so quotient by these identities
    # and all their multiples before reading powers from the tables.
    pivots, queue = {}, []

    def relation(value):
        reduced = remainder(value, pivots)
        if reduced:
            pivots[reduced.bit_length()-1] = reduced
            queue.append(reduced)

    for j, left in enumerate(tables):
        for right in tables[:j]:
            for a, b in zip(left, right):
                relation(apply(left, b) ^ apply(right, a))
    while queue:
        row = queue.pop()
        for matrix in tables:
            relation(apply(matrix, row))

    unit = remainder(unit, pivots)
    assert unit
    for matrix in tables:
        value = unit
        powers = {}
        for exponent in range(1, 513):
            value = remainder(apply(matrix, value), pivots)
            if exponent & (exponent-1) == 0:
                powers[exponent] = value
                if exponent >= 4 and powers[exponent//4] == value:
                    break
        else:
            raise AssertionError('Missing a Frobenius relation for an affine coordinate')
    # In the residue field, x^(4*2^e)=x^(2^e) implies x^4=x.
