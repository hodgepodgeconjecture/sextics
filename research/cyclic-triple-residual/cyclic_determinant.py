"""Check dominance and two actual directions for a determinant plus two products."""
from itertools import product

import numpy as np

from cyclic_complete_intersection import multiply, rank, vector, weight, P
from small_denominator_bound import add, monomials


def block(degree, parity):
    return [m for m in monomials(degree) if weight(m)[::2] == (0, parity)]


def difference(a, b):
    return {m: (a.get(m, 0) - b.get(m, 0)) % P for m in a.keys() | b.keys()}


def check():
    rng = np.random.default_rng(225)

    def generic(d, w):
        return {m: int(rng.integers(1, P)) for m in block(d, w)}

    rows = block(6, 0)
    assert len(rows) == 92
    # The determinant has successive rows (a,b,g), (c,d,h), (e,f,k).
    degrees = [(1, 0), (1, 1), (3, 0), (1, 1), (1, 0), (3, 1), (2, 0), (2, 1), (4, 0)]
    entries = [generic(*t) for t in degrees]
    a, b, g, c, d, h, e, f, k = entries
    assert rank(np.array([list(t.values()) for t in (a, d)])) == 2
    assert rank(np.array([list(t.values()) for t in (b, c)])) == 2
    q, r, s, t = [generic(3, w) for w in (0, 1, 0, 1)]

    def minor(x, y, z, w):
        return difference(multiply(x, w), multiply(y, z))

    def cofactor(i, j):
        u, v = [l for l in range(3) if l != i]
        x, y = [l for l in range(3) if l != j]
        return minor(entries[3*u+x], entries[3*u+y], entries[3*v+x], entries[3*v+y])

    # The omitted cofactor signs do not affect the ranks.
    cof = [cofactor(i, j) for i, j in product(range(3), repeat=2)]
    variables = entries + [q, r, s, t]
    derivatives = cof + [s, t, q, r]
    matrix = np.column_stack([vector(rows, {add(m, n): value for n, value in df.items()})
                              for z, df in zip(variables, derivatives) for m in z])
    assert matrix.shape == (92, 125) and rank(matrix) == 92
    print('Determinant plus two products has differential rank 92 of 92.')

    # The two shifts of q,r change their restrictions to the curve independently.
    for w, z, change in ((0, q, cof[2]), (1, r, cof[5])):
        basis = block(3, w)
        columns = [vector(basis, {add(m, n): value for n, value in cof[8].items()})
                   for m in block(1, w)] + [vector(basis, z)]
        assert rank(np.column_stack(columns + [vector(basis, change)])) == 4

    # Dimension of the sextic part of (D,L0,L1,Q,R).
    generators = [cof[8], cof[2], cof[5], q, r]
    space = np.column_stack([vector(rows, {add(m, n): value for n, value in z.items()})
                             for z in generators
                             for m in block(6-sum(next(iter(z))), weight(next(iter(z)))[2])])
    assert rank(space) == 63
    print('The two shifts move the curve. The residual ideal has invariant sextic rank 63.')


if __name__ == '__main__':
    check()
