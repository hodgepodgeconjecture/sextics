"""Filtered relations at a residue point, with the constant coefficient recorded modulo four."""
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np

from nonic_three_factor_lifts import INVERSE, PRODUCT, echelon, matmul


def scale_pair(pair, scalar):
    a, b = pair
    if scalar == 1:
        return a, b
    if scalar == 2:
        return b, a ^ b
    assert scalar == 3
    return a ^ b, a


def insert_row(pivots, low, high):
    # Two binary planes encode each F_4 row. Highest column is the pivot.
    while low | high:
        j = (low | high).bit_length()-1
        scalar = ((low >> j) & 1) + 2*((high >> j) & 1)
        if j not in pivots:
            pivots[j] = scale_pair((low, high), int(INVERSE[scalar]))
            return
        a, b = scale_pair(pivots[j], scalar)
        low ^= a
        high ^= b


def implicit_chart(equations, n):
    jac = np.array([[row.get((i,), 0) for i in range(n)] for _, row in equations], dtype=np.uint8)
    _, dependent = echelon(jac)
    _, selected = echelon(jac[:, dependent].T)
    rank = len(dependent)
    minor = jac[selected][:, dependent]
    reduced, _ = echelon(np.column_stack((minor, np.eye(rank, dtype=np.uint8))))
    inverse = reduced[:, rank:]
    assert np.array_equal(matmul(inverse, minor), np.eye(rank, dtype=np.uint8))
    constants = np.array([b for b, _ in equations], dtype=np.uint8)
    # Constant term of the implicit coordinates divided by two, reduced modulo two.
    correction = matmul(inverse, constants[selected])
    constants ^= matmul(jac[:, dependent], correction)

    pivot_polynomials = {}
    for i, combo in zip(dependent, inverse):
        row = {}
        for scalar, j in zip(combo, selected):
            if scalar:
                for term, coefficient in equations[j][1].items():
                    row[term] = row.get(term, 0) ^ int(PRODUCT[scalar, coefficient])
        assert row.pop((i,)) == 1
        assert all(not row.get((j,), 0) for j in dependent)
        parts = [[] for _ in range(1+max(map(len, row), default=0))]
        for term, coefficient in row.items():
            if coefficient:
                parts[len(term)].append((term, coefficient))
        pivot_polynomials[i] = parts
    free = [i for i in range(n) if i not in dependent]
    return pivot_polynomials, free, constants


def add_product(result, lhs, rhs):
    for a, x in lhs.items():
        for b, y in rhs.items():
            term = tuple(sorted(a+b))
            result[term] = result.get(term, 0) ^ int(PRODUCT[x, y])


def filtered_relations(equations, directions, degree):
    """Cancel every term below degree D, restrict only degree D, and track F(0)/2."""
    charts, free, constants = implicit_chart(equations, directions.shape[0])
    top = list(combinations_with_replacement(range(directions.shape[1]), degree))
    top_index = {m: j for j, m in enumerate(top)}
    tag_bit = len(top)
    lower = [m for d in range(1, degree) for m in combinations_with_replacement(free, d)]
    # Lower degrees have higher priority in row reduction. The tag and the
    # restricted top degree can be inspected only after all lower columns cancel.
    columns = {m: tag_bit+len(lower)-i for i, m in enumerate(lower)}

    @lru_cache(None)
    def project(term):
        if not term:
            return {(): 1}
        last = directions[term[-1]]
        linear = {(int(i),): int(last[i]) for i in np.flatnonzero(last)}
        out = {}
        add_product(out, project(term[:-1]), linear)
        return {m: v for m, v in out.items() if v}

    def pack(poly):
        return (sum(1 << top_index[m] for m, v in poly.items() if v & 1),
                sum(1 << top_index[m] for m, v in poly.items() if v & 2))

    @lru_cache(None)
    def top_term(term):
        return pack(project(term))

    projected_parts = {}
    for i, parts in charts.items():
        for h, part in enumerate(parts):
            out = {}
            for m, scalar in part:
                for term, coefficient in project(m).items():
                    out[term] = out.get(term, 0) ^ int(PRODUCT[scalar, coefficient])
            projected_parts[i, h] = {m: c for m, c in out.items() if c}

    @lru_cache(None)
    def top_correction(other, i, h):
        out = {}
        add_product(out, project(other), projected_parts[i, h])
        return pack(out)

    @lru_cache(None)
    def substitute(term):
        d = len(term)
        if d == degree:
            return top_term(term)
        i = next((j for j in term if j in charts), None)
        if i is None:
            return 1 << columns[term], 0
        p = term.index(i)
        other = term[:p]+term[p+1:]
        a = b = 0
        for h, part in enumerate(charts[i][1:], 1):
            if d-1+h > degree:
                break
            if d-1+h == degree:
                c, e = top_correction(other, i, h)
                a ^= c
                b ^= e
            else:
                for m, scalar in part:
                    c, e = scale_pair(substitute(tuple(sorted(other+m))), scalar)
                    a ^= c
                    b ^= e
        return a, b

    pivots = {}
    for tag, (_, row) in zip(constants, equations):
        a, b = (int(tag) & 1) << tag_bit, (int(tag) >> 1) << tag_bit
        for term, scalar in row.items():
            if len(term) <= degree:
                c, e = scale_pair(substitute(term), scalar)
                a ^= c
                b ^= e
        insert_row(pivots, a, b)
    # Echelonize once before multiplication. A positive-degree multiplier kills
    # the constant tag and pushes the previously projected top degree out of range.
    generators = []
    for a, b in pivots.values():
        parts = [[] for _ in range(degree)]
        for term, col in columns.items():
            scalar = ((a >> col) & 1) + 2*((b >> col) & 1)
            if scalar:
                parts[len(term)].append((term, scalar))
        assert not parts[1]
        generators.append(parts)
    for h in range(1, degree-1):
        for multiplier in combinations_with_replacement(free, h):
            for parts in generators:
                a = b = 0
                for d in range(2, degree-h+1):
                    for m, scalar in parts[d]:
                        term = tuple(sorted(multiplier+m))
                        if d+h == degree:
                            c, e = scale_pair(top_term(term), scalar)
                            a ^= c
                            b ^= e
                        else:
                            bit = 1 << columns[term]
                            if scalar & 1:
                                a ^= bit
                            if scalar & 2:
                                b ^= bit
                if a | b:
                    insert_row(pivots, a, b)
    rows = [[((a >> j) & 1) + 2*((b >> j) & 1) for j in range(tag_bit+1)]
            for i, (a, b) in pivots.items() if i <= tag_bit]
    return echelon(np.array(rows, dtype=np.uint8).reshape(-1, tag_bit+1))[0]
