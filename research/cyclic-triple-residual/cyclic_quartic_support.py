"""Test the two divisors from the quartic discriminant on the fixed sextic.

Work in characteristic zero, with independent column scalings to clear
fractions followed by sparse integer elimination. Run without -O.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from heapq import heapify, heappop, heappush
from math import gcd, lcm

import numpy as np
import sympy as sp

from cyclic_quartic_pairs import C, Delta, L, M, U, W
from small_denominator_bound import (add, add_weight, axes, basis_matrix, echelon, gradient,
                                     monomials, shifted,
                                     polynomial, source, sub, units, weight)


def divisors():
    u, v, t, x, y, w = axes
    H = L*U+2*U**2-2*W**2
    D = 4*U*(U+L)**3+W**2*(L**2+20*L*U-8*U**2)+4*W**4
    assert sp.expand(Delta.subs({C: U*W, M: -U**2-L*U-W**2})-H**2*D) == 0
    hom = {U: u**3, W: w**3, L: sp.Rational(5, 7)*(t**3+v*x*y)}
    for d, equation in [(6, H), (12, D)]:
        p = sp.Poly(equation.subs(hom), *axes)
        assert p.total_degree() == d and p.is_homogeneous
        terms = p.clear_denoms(convert=True)[1].as_dict()
        assert all(weight(m) == (0, 0, 0) for m in terms)
        assert remainder({m: int(x) for m, x in terms.items()})
        yield d, {m: int(x) for m, x in terms.items()}


LEAD = (0, 0, 6, 0, 0, 0)
assert polynomial[LEAD] == 7


@lru_cache(None)
def divide(m):
    """Send one monomial to its quotient and remainder by 7F, monic up to 7 in T."""
    if m[2] < 6:
        return {}, {m: 1}
    t = sub(m, LEAD)
    q, r = defaultdict(int), defaultdict(int)
    q[t] = Fraction(1, 7)
    for n, value in polynomial.items():
        if n == LEAD:
            continue
        for dst, part in zip((q, r), divide(add(n, t))):
            for key, x in part.items():
                dst[key] -= Fraction(value, 7)*x
    return dict(q), dict(r)


def remainder(poly):
    out = defaultdict(int)
    for m, x in poly.items():
        for n, y in divide(m)[1].items():
            out[n] += x*y
    return {m: x for m, x in out.items() if x}


def fields(d):
    for i in (0, 1, 3, 4, 5):
        wt = add_weight(weight(source), weight(units[i]))
        for t in monomials(d+1):
            if t[2] < 6 and weight(t) == wt:
                yield i, t


def column(D, i, t):
    """i=6 encodes a source column, otherwise a monomial in N_i."""
    terms, factor = (D, -7) if i == 6 else (gradient[i], 1)
    normal, second = defaultdict(int), defaultdict(int)
    for m, x in terms.items():
        q, r = divide(add(m, t))
        for n, y in r.items():
            normal[n] += factor*x*y
        for n, y in q.items():
            for b, v in D.items():
                second[add(n, b)] -= factor*x*y*v
    if i != 6:
        for m, x in D.items():
            if m[i] != t[i]:
                second[sub(add(t, m), units[i])] += x*(t[i]-m[i])
    out = {(j, m): x for j, part in enumerate((normal, remainder(second)))
           for m, x in part.items() if x}
    denominator = lcm(*(x.denominator for x in out.values()))
    return {m: x.numerator*(denominator//x.denominator) for m, x in out.items()}


def rank(columns):
    """Pivot on a shortest remaining row, choosing a sparse column on that row."""
    table = {}
    for j, col in enumerate(columns):
        for m, x in col.items():
            table.setdefault(m, {})[j] = x
    rows = list(table.values())
    supports = [set() for _ in columns]
    for i, row in enumerate(rows):
        for j in row:
            supports[j].add(i)
    queue = [(len(row), i) for i, row in enumerate(rows)]
    heapify(queue)
    count = 0
    while queue:
        size, i = heappop(queue)
        pivot = rows[i]
        if size != len(pivot):
            continue
        j = min(pivot, key=lambda k: (len(supports[k]), abs(pivot[k]), k))
        rows[i] = {}
        for k in pivot:
            supports[k].remove(i)
        for h in list(supports[j]):
            old = rows[h]
            c = gcd(pivot[j], old[j])
            a, b = pivot[j]//c, old[j]//c
            row = {k: a*x for k, x in old.items()}
            for k, x in pivot.items():
                v = row.get(k, 0)-b*x
                if v:
                    row[k] = v
                    if k not in old:
                        supports[k].add(h)
                else:
                    del row[k]
                    supports[k].remove(h)
            assert j not in row
            if row:
                content = gcd(*row.values())
                if content > 1:
                    row = {k: x//content for k, x in row.items()}
                if len(row) != len(old):
                    heappush(queue, (len(row), h))
            rows[h] = row
        count += 1
    assert not any(rows) and not any(supports)
    return count


def kernel(matrix):
    """Return a basis of the kernel in rows modulo 101."""
    reduced, pivots = echelon(matrix, True, 101)
    free = [j for j in range(matrix.shape[1]) if j not in pivots]
    lines = np.eye(matrix.shape[1], dtype=np.int64)[free]
    lines[:, pivots] = -reduced[:len(pivots), free].T % 101
    assert not np.any(lines @ matrix.T % 101)
    return lines


def cubic_lines():
    """Exclude every nonzero linear combination of U,W,L, allowing both parities."""
    jac = [shifted(gradient[i], m) for i in range(6) for m in monomials(4)
           if weight(m)[:2] == weight(units[i])[:2]]
    labels = [m for m in monomials(6) if max(m) <= 4 and weight(m)[:2] == (0, 0)]
    u = {(3, 0, 0, 0, 0, 0): 1}
    w = {(0, 0, 0, 0, 0, 3): 1}
    ell = {(0, 0, 3, 0, 0, 0): 1, (0, 1, 0, 1, 1, 0): 1}
    # The order of the three blocks matches monomials(1,3).
    assert list(monomials(1, 3)) == [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
    mat = basis_matrix(jac+[shifted(form, m) for form in (ell, w, u) for m in labels])
    assert len(labels) == 82 and len(jac) == 153 and mat.shape == (345, 399)
    left = kernel(mat[:, :len(jac)].T)
    assert len(left) == 345-153
    first = left @ mat[:, len(jac):] % 101
    solutions = kernel(first).reshape(-1, 3, len(labels))
    sizes = [len(solutions)]
    # Compute the spaces of common coefficient arrays. For every one
    # of the three coordinate directions, the preceding array has to
    # lie in the previous kernel. Agree on their common entries.
    for d in range(2, 6):
        blocks, equations = {}, []
        for j in range(3):
            for i, m in enumerate(monomials(d-1, 3)):
                n = add(m, units[j][:3])
                part = np.zeros((len(labels), 3, len(solutions)), dtype=np.int64)
                part[:, j, :] = solutions[:, i, :].T
                if n in blocks:
                    equations.append(part-blocks[n])
                else:
                    blocks[n] = part
        width = 3*len(solutions)
        coeff = kernel(np.vstack(equations).reshape(-1, width))
        keys = list(monomials(d, 3))
        rebuild = np.hstack([blocks[n].reshape(len(labels), width).T for n in keys])
        solutions = (coeff @ rebuild % 101).reshape(len(coeff), len(keys), len(labels))
        sizes.append(len(solutions))
    assert sizes == [72, 48, 8, 5, 0]
    print('All cubics in the net, coefficient array dimensions at 101:', sizes)


def main():
    labels = [m for m in monomials(6) if max(m) <= 4 and weight(m) == weight(source)]
    assert len(labels) == 41 and source in labels
    cubic_lines()
    for d, D in divisors():
        cols = [column(D, i, t) for i, t in fields(d)]
        first = rank(cols)
        total = rank(cols+[column(D, 6, m) for m in labels])
        print('Degree', d, 'field columns', len(cols), 'ranks', first, total)
        assert (len(cols), first) == {6: (346, 346), 12: (2859, 2803)}[d]
        assert total-first == len(labels)


if __name__ == '__main__':
    main()
