"""Test a whole pencil and the four marks in the symmetric patterns."""
import numpy as np

from cyclic_quartic_double import ST, mul, rank, solve, echelon
from cyclic_quartic_odd import candidates, gram, split, value
from cyclic_quartic_radical import (coefficient, dot, filter_flags, inverse, neg,
                                    plus, pw, quadratic, times, total)
from cyclic_quartic_radical_lift import Projection, at_marks


def moving():
    data = filter_flags()
    n, a, b, _, _, chi, _ = data
    ok = np.ones(len(n), bool)
    for t in range(4):
        u = plus(a, times(b, t))
        delta = times(3, coefficient(n, u, [0, 1, 1, 1, 2, 3], 3))
        delta = plus(delta, times(4, total(times(pw(n, 3), pw(u, 3)))))
        omega = times(3, plus(coefficient(n, u, [0, 3, 3, 3], 1),
                              coefficient(n, u, [1, 1, 1, 3], 1)))
        ok &= times(quadratic(n, u), omega) == times(chi, delta)
    assert sum(ok) == 240
    print('Exactly 240 of the 3,180 regular flags satisfy the pencil identity.')
    return [x[ok] for x in data]


def regular_test(row, data):
    n, a, b, beta, gamma, chi, zeta = data
    z, l, p, v, g = split(row, gram(row, row[3]))
    k = next(c for c in range(1, 5) if not np.any((mul(p, p)-z-c*mul(v, v)) % 5))
    vm, jm, zm = at_marks(z, p, v)
    assert np.all(zm)
    assert any(np.any(times(vm[i], jm) != times(vm, jm[i])) for i in range(4))
    u2 = times(plus(jm, neg[times(2, zm)]), inverse[k])
    s = np.array([value(mul(ST, l), t) for t in [1, 1, 4, 4]])
    i, j = np.indices([24, 24]).reshape(2, -1)+1
    aa = times(dot(a, a)[:, None], pw(i, 6))
    bb = times(dot(b, b)[:, None], pw(j, 6))
    for sign in [1, 4]:
        ix, m = np.where((aa == times(sign, g[0, 0])) & (bb == times(sign, g[1, 1])))
        assert len(ix) == 240*36
        scalars = [times(beta[ix], i[m], i[m]), times(gamma[ix], j[m], j[m]),
                   times(zeta[ix], i[m], j[m]), times(chi[ix], sign)]
        marked = plus(*(times(x[:, None], y) for x, y in zip(scalars, [u2, jm, vm, s])))
        assert np.all(np.any(marked != 0, axis=1))


def exceptional_test(row):
    # x=N, y=eta*N, T=A V, v=C J. The unmarked equations projected
    # into the two-dimensional quotient are cubics in the two variables
    # left by the marks. Eliminate the homogeneous cubic in one row.
    a = Projection(row)
    z, l, p, v, g = a.data
    vm, jm, zm = at_marks(z, p, v)
    if np.all(vm):
        return 0
    assert sum((vm == 0) & (jm == 0)) == 1
    assert sum((vm == 0) & (jm != 0)) == 1
    assert np.all(zm)
    u, w = np.array([1, 0, 4, 0, 0]), np.array([0, 1, 0, 4, 0])
    cubic = np.stack([a.test(a.R, a.J, *([u]*(3-i)+[w]*i)) for i in range(4)], axis=1)
    cubic = cubic*[1, 3, 3, 1] % 5
    assert rank(cubic) == 1
    col = echelon(cubic)[1][0]
    lam = solve(cubic[:, col:col+1].T)[1][:, 0]
    assert not np.any(lam@cubic % 5)

    def degree_two(*fs):
        return np.array([lam@a.test(*fs, *([u]*(2-i)+[w]*i)) for i in range(3)])*[1, 2, 1] % 5

    assert not np.any(degree_two(a.J, a.V, a.V, a.V))
    assert not np.any(degree_two(a.R, a.R))
    for basis in np.eye(5, dtype=int)[:4]:
        assert not np.any(degree_two(a.R, a.J, basis))
    q = degree_two(a.R, a.J, np.eye(5, dtype=int)[4])
    c = next(x for x in cubic if np.any(x))
    sylvester = np.column_stack([np.pad(c, (j, 1-j)) for j in range(2)]
                                + [np.pad(q, (j, 2-j)) for j in range(3)])
    assert rank(sylvester) == 5
    return 1


if __name__ == '__main__':
    data = moving()
    count, special = 0, 0
    for row in candidates():
        if row[3] < 0:
            continue
        h = gram(row, row[3])
        if rank(h) == 2 and np.array_equal(h, h.T):
            regular_test(row, data)
            count += 1
            special += exceptional_test(row)
    assert (count, special) == (12, 4)
    print('No pencil survivor vanishes at all four marks in any symmetric pattern.')
    print('Four rank-five resultants for the final six exceptional flags.')
