"""Test first-order ordinary lifts of the 12 Fermat joins times every monomial cubic."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from small_denominator_bound import add, echelon, monomials, polynomial, source, sub, units

SIXTH = [tuple(6 * e for e in u) for u in units]
MIXED = [m for m, c in polynomial.items() if c == 5]
assert len(MIXED) == 6 and len({tuple(e % 6 for e in m) for m in MIXED}) == 6


@lru_cache(None)
def lifts(label, degree):
    rest = degree - sum(label)
    if rest < 0 or rest % 6:
        return []
    return [tuple(x + 6*y for x, y in zip(label, m)) for m in monomials(rest // 6)]


def character(*terms):
    return tuple(sum(x) % 6 for x in zip(*terms))


def matrix(subset, cubic, mixed):
    base = add(source, cubic)
    divergence = sum(base[i] + 1 for i in subset)
    denominator = [add(cubic, SIXTH[j]) for j in subset]
    columns = []
    for exp in lifts(character(cubic, mixed), 9):
        columns.append({(0, add(source, exp)): -6,
                        (1, add(base, exp)): divergence - sum(exp[i] for i in subset)})
    for i in range(6):
        for exp in lifts(character(source, cubic, mixed, units[i]), 10):
            derivative = sub(exp, units[i])
            column = defaultdict(int)
            column[0, add(derivative, SIXTH[i])] = 6
            for term in denominator:
                coefficient = exp[i] - term[i]
                if coefficient:
                    column[1, add(derivative, term)] += coefficient
            columns.append(column)
    for exp in lifts(character(source, cubic, cubic, mixed), 12):
        columns.append({(1, add(exp, t)): -1 for t in SIXTH})
    columns.append({(0, add(base, mixed)): -sum(mixed[i] for i in subset)})
    keys = sorted(set().union(*columns))
    return [[col.get(key, 0) for col in columns] for key in keys]


def obstructions(subset, cubic):
    rational = at_five = False
    for mixed in MIXED:
        rows = matrix(subset, cubic, mixed)
        if not at_five:
            at_five = len(rows[0]) - 1 in echelon(rows, prime=5)[1]
        if not rational:
            full = DomainMatrix.from_list(rows, sp.ZZ)
            rational = full.rank() > full[:, :-1].rank()
        if rational and at_five:
            break
    return rational, at_five


if __name__ == '__main__':
    count = 0
    for i in (0, 3):
        for pair in combinations((1, 2, 4, 5), 2):
            for cubic in monomials(3):
                assert all(obstructions((i, *pair), cubic))
                count += 1
    assert count == 672
    print(count, 'Fermat seeds obstructed over Q to first order and modulo 25')
