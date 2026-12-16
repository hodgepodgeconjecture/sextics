"""Exact ranks of source multiplication in degree nine, including inherited classes."""
from math import gcd

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from octic_equations import coefficients, residual_rows
from octic_source_lift import algebra, hilbert, jacobian_rank, load_lift


def rational_rank(rows):
    return DomainMatrix.from_list(rows, sp.ZZ).rank() if rows else 0


def sparse_integer_pivots(columns):
    """Fraction-free sparse elimination. Choose pivots by expected fill-in."""
    by_term = {}
    for j, column in enumerate(columns):
        for term, value in column.items():
            if value:
                by_term.setdefault(term, {})[j] = int(value)
    rows = list(by_term.values())
    support = [set() for _ in columns]
    for i, row in enumerate(rows):
        for j in row:
            support[j].add(i)
    while True:
        choices = []
        for j, active in enumerate(support):
            if active:
                i = min(active, key=lambda k: (len(rows[k]), k))
                fill = (len(active) - 1) * (len(rows[i]) - 1)
                choices.append((fill, len(active), len(rows[i]), j, i))
        if not choices:
            return
        _, _, _, j, i = min(choices)
        pivot = rows[i]
        for k in pivot:
            support[k].remove(i)
        rows[i] = {}
        for target in list(support[j]):
            old = rows[target]
            divisor = gcd(pivot[j], old[j])
            left, right = pivot[j] // divisor, old[j] // divisor
            row = {k: left * value for k, value in old.items()}
            for k, value in pivot.items():
                coefficient = row.get(k, 0) - right * value
                if coefficient:
                    row[k] = coefficient
                    if k not in old:
                        support[k].add(target)
                elif k in row:
                    del row[k]
                    support[k].remove(target)
            content = gcd(*row.values())
            rows[target] = {k: v // content for k, v in row.items()} if content > 1 else row
        yield j, pivot


def sparse_integer_rank(columns):
    return sum(1 for _ in sparse_integer_pivots(columns))


def ranks(character, octic):
    monomials = [m for m in algebra.monomials(9) if algebra.weight(m) == character]
    jacobian = algebra.jacobian_columns(9, character)
    position = {m: i for i, m in enumerate(monomials)}
    relations = np.zeros((len(jacobian), len(monomials)), dtype=np.int64)
    for row, column in zip(relations, jacobian):
        for m, value in column.items():
            row[position[m]] = value
    pivots = set(algebra.echelon(relations)[1])
    basis = [m for i, m in enumerate(monomials) if i not in pivots]
    # The modular minor attains the Koszul rank, so the complement works over Q.
    assert len(basis) == hilbert(9, character)
    output = algebra.add_weight(character, algebra.weight(algebra.source))
    target_ideal = algebra.jacobian_columns(15, output)
    images = [{algebra.add(m, algebra.source): 1} for m in basis]
    spanning = algebra.echelon(algebra.basis_matrix(target_ideal))[1]
    assert len(spanning) == jacobian_rank(15, output)
    independent = [target_ideal[i] for i in spanning]
    augmented = sparse_integer_rank(independent + images)
    inherited = [algebra.shifted(octic, u) for u in algebra.units if algebra.weight(u) == character]
    old_rows, old_rank = residual_rows(jacobian + inherited, len(jacobian))
    assert old_rank == len(pivots)
    return len(basis) + len(independent) - augmented, rational_rank(old_rows)


if __name__ == '__main__':
    octic = coefficients(load_lift()[0])
    expected = [19, 19, 19, 17, 20, 16, 1, 0, 0, 0, 0, 0, 1, 2, 0, 3, 0, 3]
    results = []
    for h, dimension in zip(algebra.weights, expected, strict=True):
        k, old = ranks(h, octic)
        assert k == dimension
        results.append((k, old))
        print(h, 'kernel', k, 'inherited', old, flush=True)
    assert [old for _, old in results] == [1, 2, 0, 0, 0, 0, 1] + [0] * 11
    print('total', sum(k for k, old in results), 'inherited', sum(old for k, old in results))
