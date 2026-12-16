"""Exact checks for the three-parameter family in cyclic-prym-graphs.md.

The end determinants use the same box convention as the two-parameter
replay. All reductions that transfer coordinate support are rational.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement

import numpy as np
import sympy as sy

from cyclic_five_direction_growth import rank
from cyclic_two_parameter_simplicity import MIXED, layers
from small_denominator_bound import add, polynomial, source, weight


BETA = {tuple(map(int, t)): 1 for t in ('000033', '000213', '013200', '400101')}
GAMMA = {(2, 2, 0, 0, 0, 2): 1}
MOVES = (MIXED, BETA, GAMMA)


def shifts(left, right):
    index = {v: j for j, v in enumerate(right)}
    out = []
    for move in MOVES:
        mat = np.zeros((len(left), len(right)), dtype=np.int64)
        for i, v in enumerate(left):
            for a, coeff in move.items():
                j = index.get(add(a, v))
                if j is not None:
                    mat[i, j] += coeff
        out.append(mat)
    return out


def simplicity():
    assert all(weight(a) == (0, 0, 0) and sum(a) == 6 for move in MOVES for a in move)
    first, middle, last = layers()
    assert list(map(len, (first, middle, last))) == [41, 119, 26]
    assert source in first
    up, down = shifts(first, middle), shifts(middle, last)
    tests = [sy.Matrix(np.vstack(up)), sy.Matrix(np.hstack(down).T)]
    assert [m.rank() for m in tests] == [98, 68]
    keep = list(range(119))
    sizes = [119]
    while keep:
        test = tests[(len(sizes)-1) % 2]
        red, pivots = test[:, keep].rref()
        kill = {j for i, j in enumerate(pivots)
                if sum(x != 0 for x in red.row(i)) == 1}
        assert kill
        keep = [c for i, c in enumerate(keep) if i not in kill]
        sizes.append(len(keep))
    assert sizes == [119, 65, 24, 4, 1, 0]
    print("Middle ranks 98 and 68, remaining coordinates over Q", sizes)

    rng = np.random.default_rng(42)
    mat = np.zeros((1066, 1066), dtype=np.int64)
    for i, j in combinations_with_replacement(range(3), 2):
        composite = up[i] @ down[j]
        assert np.array_equal(composite, up[j] @ down[i])
        mat += np.kron(composite, rng.integers(0, 2, (26, 41)))
    for prime in (101, 109):
        assert rank(mat, prime) == 1066
        print("End rank 1066 modulo", prime)


def zero(expr):
    assert sy.cancel(expr) == 0


def family():
    r, c, d, s, w, T = sy.symbols('r c d s w T')
    alpha, beta, gamma = sy.symbols('alpha beta gamma')
    coords = r*w**2, 1, T, c*w**3, d*w**3, w

    def eval_poly(terms):
        return sum(v*sy.prod(x**j for x, j in zip(coords, e)) for e, v in terms.items())

    F = (sum(x**6 for x in coords)
         + sum(t*eval_poly(move) for t, move in zip((alpha, beta, gamma), MOVES)))
    ell = alpha*(r**3+r*d+c*d)+beta*c**2
    m = r**6+alpha*(r**3*c*d+r**2*c*d+r*d**3)+beta*(d**3+c**2*d+r**4*c)
    C = 1+gamma*r**2
    n = c**6+d**6
    model = T**6+ell*s*T**3+1+C*s+m*s**2+n*s**3
    zero(F-model.subs(s, w**6))
    zero(7*F.subs({alpha: sy.Rational(5, 7), beta: 0, gamma: 0})-eval_poly(polynomial))
    print("All three velocities and the protected polynomial OK")


def table():
    C, m, ell, n, p, s = sy.symbols('C m ell n p s')
    V = 2*(C**2-3*p)
    U = 9*n-C*p
    W = 2*(p**2-3*C*n)
    D = sy.discriminant(1+C*s+p*s**2+n*s**3, s)
    zero(27*D - 4*(C**2-3*p)**3 + (2*C**3-9*C*p+27*n)**2)
    b = m-ell**2/4
    g = (p-b)*(m-p)**2
    f = g*D**5
    M = 1/(p-b)+2/(p-m)
    norm = {p: p/C**2, m: m/C**2, ell: ell/C, n: n/C**3, C: 1}
    for poly, degree in ((D, 6), (f, 36), (U, 3), (V, 2)):
        zero(poly.subs(norm, simultaneous=True)*C**degree-poly)

    def conn(X, a):
        # Separate the two logarithmic derivatives to keep reductions small.
        return X.diff(a)-X*(g.diff(a)/g+5*D.diff(a)/D)/6

    zero(conn(U, C)-conn(W, p)-W*M/6)
    zero(conn(U, m)-U*M/6)
    zero(conn(U, n)-conn(V, p)-V*M/6)
    for X in (U, V):
        zero(conn(X, ell)+ell*X/(12*(p-b)))
    print("Cusp, normalizations, two exact corrections and all five graph formulas OK")


if __name__ == '__main__':
    family()
    table()
    simplicity()
