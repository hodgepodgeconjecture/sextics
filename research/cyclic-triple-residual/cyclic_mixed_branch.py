"""Two cubic branch divisors and independent base forms of degrees 3,4,5.

A symmetric Gram matrix determines a unique polynomial in these degrees
and conversely there is at most one such matrix for a given polynomial.
"""
from collections import defaultdict
from itertools import product

import numpy as np
import sympy as sp

from cyclic_genus_four import kernel, rank
from cyclic_genus_four_node import multiply
from small_denominator_bound import echelon, polynomial


def forms(d, projective=True):
    for v in product(range(5), repeat=d+1):
        first = next((x for x in v if x), 0)
        if first and (not projective or first == 1):
            yield v


def mul(*v):
    return multiply(v, 5)


def branch_pairs():
    # One triple for each Frobenius cycle type.
    t = sp.Symbol('t')
    for b in ((0, 1, 1, 0), (1, 0, 0, 1), (1, 1, 0, 1)):
        for c in forms(3):
            f = sp.Poly(sum(int(x)*t**i for i, x in enumerate(mul(b, c))), t, modulus=5)
            if f.degree() >= 5 and f.gcd(f.diff()).degree() == 0:
                yield b, c


def check_cubic(rows, ell, u, b, c):
    # Modulo five the equation is the sum of four sixth powers,
    # B^4 C^2 L^6 and B^2 C^4 U^6, up to the unit seven.
    a, h = mul(b, b, c), mul(b, c, c)
    partials = [mul(*([v]*5)) for v in rows] + [
        mul(a, a, *([ell]*5)), mul(h, h, *([u]*5)),
        (4*mul(a, b, c, *([ell]*6))+2*mul(h, c, c, *([u]*6))) % 5,
        (2*mul(a, b, b, *([ell]*6))+4*mul(h, b, c, *([u]*6))) % 5]
    jac = np.column_stack([np.pad(df, (i, 19-len(df)-i))
                           for df in partials for i in range(20-len(df))])
    assert jac.shape == (19, 26) and rank(jac) == 19


def check(d, pairs):
    i, j = np.tril_indices(d+1)
    linear = np.array([[int(k == 5*r+s)+int(r != s and k == 5*s+r)
                        for r, s in zip(i, j)] for k in range(6*d+1)], dtype=np.int64)
    assert rank(linear) == len(i)
    constraints = kernel(linear.T)
    red, _ = echelon(np.column_stack([linear, np.eye(6*d+1, dtype=np.int64)]), True, 5)
    inverse = red[:len(i), len(i):]
    us, ls = list(forms(d-3)), list(forms(d-3, False))

    def powers(pool):
        return np.stack([mul(*([v]*6)) for v in pool])

    u6, l6 = powers(us), powers(ls)

    def shifted(sixth, cube):
        h = mul(cube, cube)
        return sixth @ np.stack([np.pad(h, (k, sixth.shape[1]-1-k)) for k in range(sixth.shape[1])]) % 5

    base = ((0, 0, 1, 2), (0, 0, 4, 2), (2, 1, 0, 0), (3, 1, 0, 0))
    hits = 0
    for b, c in pairs:
        x = shifted(u6, mul(b, c, c))
        y = shifted(l6, mul(b, b, c))
        table = defaultdict(list)
        for k, w in enumerate(y @ constraints.T % 5):
            table[tuple(w)].append(k)
        for h, w in enumerate(-x @ constraints.T % 5):
            for k in table[tuple(w)]:
                rhs = -(x[h]+y[k]) % 5
                v = inverse @ rhs % 5
                assert not np.any((linear @ v-rhs) % 5)
                g = np.zeros((d+1, d+1), dtype=np.int64)
                g[i, j] = g[j, i] = v
                piv = echelon(g, prime=5)[1]
                if len(piv) != 4:
                    continue
                disc = int(sp.Matrix(g[np.ix_(piv, piv)]).det()) % 5
                assert disc
                if disc not in (1, 4):
                    continue
                hits += 1
                assert b == (1, 0, 0, 1) and c == (1, 0, 0, 4)
                assert ls[k] in (us[h], tuple(-z % 5 for z in us[h]))
                rows = np.stack([mul(v, us[h]) for v in base])
                assert not np.any((rows.T @ rows-g) % 5)
                if d == 3:
                    check_cubic(rows, ls[k], us[h], b, c)
    assert hits == 2*len(us)
    print('Base degree', d, 'has', hits, 'normalized Gram data.',
          'Cubic Jacobian rank 19.' if d == 3 else 'All have the common factor U.')


if __name__ == '__main__':
    assert {m: c % 5 for m, c in polynomial.items() if c % 5} == {
        tuple(6*int(i == j) for i in range(6)): 2 for j in range(6)}
    pairs = list(branch_pairs())
    for d in (3, 4, 5):
        check(d, pairs)
