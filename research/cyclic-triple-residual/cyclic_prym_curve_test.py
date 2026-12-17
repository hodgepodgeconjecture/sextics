"""Curve and surface evaluations for the Fermat join, over the rationals.

Python 3.10 or later. No external dependencies.
Prepared with OpenAI Codex assistance.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod


def rank(rows):
    pivots = {}
    for row in rows:
        row = list(map(Q, row))
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in pivots:
                pivots[i] = [x/row[i] for x in row]
                break
            row = [x-row[i]*y for x, y in zip(row, pivots[i])]
    return len(pivots)


def small(c):
    # At T = 0 use v^6 = -1, y = -1/(cv), w^6 = -1-y^6.
    v6 = Q(-1)
    y6 = 1/(v6*c**6)
    w6 = -1-y6
    assert c and w6 and c**6 != 1
    curve = 36/(36*c*v6*w6)
    # At w = 0 the order of the two factors in the residue is reversed.
    opposite_y6 = Q(-1)
    opposite_v6 = 1/(c**6*opposite_y6)
    t6 = -1-opposite_v6
    assert -36/(36*c*opposite_y6*t6) == -curve

    # Independent evaluation on T = w = 0. Average s/(1+c*s)
    # in Q[s]/(s^6-1), s = vy, by computing the multiplication trace.
    m = [[Q(i == j)+c*((j+1) % 6 == i) for j in range(6)]
         + [Q((j+1) % 6 == i) for j in range(6)] for i in range(6)]
    for j in range(6):
        m[j] = [x/m[j][j] for x in m[j]]
        for i in range(6):
            if i != j:
                m[i] = [x-m[i][j]*y for x, y in zip(m[i], m[j])]
    surface = sum(m[i][i+6] for i in range(6))/6
    assert surface == curve == c**5/(c**6-1)
    return curve


def large():
    # The projections use the sixth powers of v/u and y/x.
    branch = ((1, 0), (0, 1), (1, -1))
    m = ((1, 2), (3, 5))
    assert m[0][0]*m[1][1] != m[0][1]*m[1][0]
    for (u, v), (x, y) in product(branch, repeat=2):
        assert u*x+2*u*y+3*v*x+5*v*y

    a, b = range(1, 5), range(5, 8)
    grid = []
    for i, j in product(range(1, 8), repeat=2):
        first = prod(i-k for k in a)*prod(j-k for k in b)
        second = prod(i-k for k in b)*prod(j-k for k in a)
        if first or second:
            continue
        assert 1+2*j**6+3*i**6+5*i**6*j**6
        assert (i in a and j in a) or (i in b and j in b)
        grid.append((i, j))
    assert len(grid) == 25

    # Work in the etale algebra of the 42 points on either plane curve.
    # Each slot i has basis 1,T,...,T^5 and T^6 = -1-i^6.
    def evaluation(indices, degree):
        columns = [(j, k) for k in range(6) for j in range(degree-k+1)]
        return [[(i**j if k == t else 0) for j, k in columns]
                for i in indices for t in range(6)]

    r = rank(evaluation(range(1, 8), 11))
    q = rank(evaluation(a, 3))
    assert (r, q) == (42, 10)
    # Trace-dual to T^j under division by 6*T^5 is T^(5-j).
    for i, j, k in product(range(1, 8), range(6), range(6)):
        e, f = divmod(j-k, 6)
        trace = 0 if f else Q(-1-i**6)**e
        assert trace == int(j == k)
    print("Grid", 36*len(grid), "points, interpolation rank per factor", r,
          "product pairing rank", q*q)


if __name__ == "__main__":
    for value in (2, 3, -2, Q(2, 3)):
        print("Parameter", value, "both evaluations", small(Q(value)))
    assert small(Q(2)) == Q(32, 63)
    large()
