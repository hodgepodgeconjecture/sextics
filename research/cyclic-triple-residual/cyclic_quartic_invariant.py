"""Invariant fibers of the degree-three pencil. See cyclic-quartic-invariant.md.

All finite checks use a+5*b for a+b*lambda, lambda^2=3, in F_25. Binary
forms are in ascending t-degree on s=1. The marking gcd tests and the
nonzero polynomial tests are over the algebraic closure.
"""
from collections import Counter
from itertools import combinations, product
from math import comb

import numpy as np

from cyclic_quartic_double import D, ST, record
from cyclic_quartic_double_unitary import jac, mm, neg, times as mul, total
from cyclic_quartic_exchanges import UNITS
from cyclic_quartic_field import divide, gcd, linearization, squarefree
from cyclic_quartic_full import ev, inv, ker, rank25
from cyclic_quartic_radical import dot, flags, inverse, plus, pw, quadratic, times


def models():
    # k, g, l. For each choice of the zero of l take both fixed fibers.
    data = [
        ([1, 2, 19, 22], [2, 4, 23, 14], [5, 20]),
        ([1, 3, 19, 8], [2, 1, 23, 16], [5, 5]),
        ([3, 4, 7, 14], [1, 3, 19, 8], [10, 10]),
        ([3, 1, 7, 16], [1, 2, 19, 22], [10, 15]),
    ]
    rows = [tuple(np.array(x, int) for x in row) for row in data]
    for i, (k, g, l) in enumerate(rows):
        z, b = mul(k, g), mul(k, l)
        assert squarefree(z)
        assert np.array_equal(plus(mul(k, k, k), times(3, mul(g, g, g))), mul(D, l, l, l))
        assert rank25(np.stack([k, g, mul(ST, l)])) == 3
        k1, g1, l1 = rows[3-i]
        assert all(rank25(np.stack(pair)) == 1 for pair in [(k, g1), (g, k1), (l, l1)])
        assert plus(*times(l, ev(1, 1 if i in (0, 3) else 4))) == 0
        values = []
        for t in (1, 4):
            u = plus(*times(z, ev(6, t)))
            assert u
            roots = np.flatnonzero(pw(np.arange(25), 2) == u)
            assert len(roots) == 2
            v = [plus(*times(f, ev(3, t))) for f in (k, g, mul(ST, l))]
            values.extend([v+[w] for w in roots])
        marks = np.array(values)
        assert rank25(marks[::2, :2]) == 2  # the two g/k values differ
        yield z, b, k, marks


def remainder(f, k):
    v = f.copy()
    for j in range(len(f)-4, -1, -1):
        v[j:j+4] = plus(v[j:j+4], neg[times(v[j+3], inverse[k[3]], k)])
    return v[:3]


def mixed(z, b, k):
    """Quadratic residual and the map on one even and one odd tangent."""
    g, l = divide(z, k), divide(b, k)
    j, o, _ = linearization(z, b, k)
    o = o[:, [0, *range(3, 11)]]  # discard two unused columns
    x, dual = ker(o), ker(o.T)
    assert len(x) == 3 and rank25(j) == 12
    basis = np.eye(4, dtype=int)[:3]
    square = np.stack([mul(k, k, k, k, v, w) for v, w in product(basis, repeat=2)]).T
    q = mm(ker(j.T), square)
    assert rank25(q) == 1
    q = q[np.any(q, axis=1)][0].reshape(3, 3)
    d = np.array([[1, 0, 4, 0], [0, 1, 0, 4]])
    h = np.stack([remainder(f, k) for f in d])
    assert rank25(q) == 3 and rank25(mm(mm(h, q), h.T)) == 2

    def odd_along(w):
        # Only the coefficient linear in w is needed. Freeze k^5.
        ak = plus(k, w)
        az = plus(z, times(2, mul(g, w)))
        ab = plus(b, times(2, mul(l, w)))
        grad = [mul(*[k]*5), np.zeros(16, int), np.zeros(16, int),
                times(4, mul(az, az)), times(2, mul(D, ab, ab)), np.zeros(12, int)]
        mat = jac([grad], 0)[:, :24]
        cols = [mat[:, i] for i in [0, 12, 13, 14, 15, 19, 20]]
        for s in (1, 2):
            move = np.hstack([np.pad(times(f[s:], weight), (0, s))
                              for f, weight in zip([ak, np.zeros(8, int), az, ab], [1, 1, 2, 2])])
            cols.append(total(times(mat, move)))
        return np.stack(cols, axis=1)[:16]

    assert np.array_equal(odd_along(np.zeros(4, int)), o)
    # The polynomial has degree at most three after freezing the fifth power.
    deriv = [plus(*[times(4, inverse[t], odd_along(times(t, v))) for t in (1, 2, 3, 4)])
             for v in basis]
    image = np.hstack([mm(a, x.T) for a in deriv])
    tensor = mm(dual, image)
    assert rank25(tensor) == 3

    # Changes of the odd row at z=0 on the three discs. The twisted
    # branch column represents twice the change of that row.
    moves = []
    for row in x:
        c = np.pad(times(3, row[1:5]), (0, 3))
        for s in (1, 2):
            c = plus(c, times(row[6+s], np.pad(z[s:], (0, s))))
        moves.append(remainder(c, k))
    assert rank25(np.stack(moves)) == 3
    multiplication = np.stack([remainder(mul(v, w), k) for v in basis for w in moves]).T
    assert rank25(np.vstack([multiplication, tensor])) == 3
    combined = np.c_[o, image]
    mult = np.stack([mul(k, k, w) for w in np.eye(10, dtype=int)]).T
    assert rank25(combined) == 9 and rank25(np.c_[combined, mult]) == 10
    test = mm(ker(combined.T), mult)
    assert rank25(test) == 1
    return test[np.any(test, axis=1)][0]


def coefficient(n, a, b, slots, i, j):
    """Coefficient of X^i V^j in the monomial evaluated on n+aV+bX."""
    value = 0
    for u in combinations(range(len(slots)), i):
        for v in combinations([p for p in range(len(slots)) if p not in u], j):
            term = [(b if ix in u else a if ix in v else n)[:, y] for ix, y in enumerate(slots)]
            value = plus(value, times(*term))
    return value


def error(n, a, b, h, i, j):
    """Divided pure and mixed coefficients, for R^h X^i V^j."""
    if h == 0:
        factor = comb(6, i)*comb(6-i, j)
        assert factor % 5 == 0
        pure = total(times(*([n]*(6-i-j)+[a]*j+[b]*i)))
        return plus(times((factor//5) % 5, pure),
                    times(3, coefficient(n, a, b, [0, 1, 1, 1, 2, 3], i, j)))
    slots = [[0, 3, 3, 3], [1, 1, 1, 3]] if h == 1 else [[2, 3]]
    return times(3, plus(*[coefficient(n, a, b, w, i, j) for w in slots]))


def support(n):
    return ''.join(t for t, c in zip('vTxy', n) if c)


def orientations():
    n, b, a = flags()
    norm = pw(np.arange(25), 6)
    scale = np.array([np.flatnonzero(norm == t)[0] for t in range(5)])
    a = times(a, scale[inverse[dot(a, a)]][:, None])
    b = times(b, scale[times(3, inverse[dot(b, b)])][:, None])
    assert np.all(dot(a, a) == 1) and np.all(dot(b, b) == 3)
    beta = error(n, a, b, 0, 2, 0)
    delta = error(n, a, b, 0, 3, 0)
    chi = error(n, a, b, 1, 0, 0)
    omega = error(n, a, b, 1, 1, 0)
    zeta = error(n, a, b, 0, 1, 1)
    assert np.array_equal(beta, quadratic(n, b))
    low = (beta == 0) & (chi == 0)
    special = (zeta == 0) & low & (delta == 0) & (omega == 0)
    assert Counter(map(support, n[special])) == {'vx': 120, 'xy': 6}
    xy = special & (n[:, 3] != 0)
    assert set(map(support, b[xy])) == {'T'} and set(map(support, a[xy])) == {'v'}
    regular = (zeta == 0) & ~low & (times(beta, omega) == times(chi, delta))
    ids = np.flatnonzero(regular)
    assert len(ids) == 492
    rho = np.where(beta != 0, times(delta, inverse[beta]), times(omega, inverse[chi]))
    ix, p, q = np.array(list(product(ids, UNITS, UNITS))).T
    shifted = plus(b, times(rho[:, None], n))
    print('65,520 flags. 126 exceptional and 492 regular with zero polar coefficient.')
    return n[ix], times(p[:, None], a[ix]), times(q[:, None], shifted[ix])


def ell(x):
    return plus(pw(x[:, 1], 3), times(x[:, 0], x[:, 2], x[:, 3]))


def marking(n, a, b, marks):
    # The odd part of the free section has already been absorbed into b.
    # Use the gcd of the two cubics so all algebraic roots count.
    table = inv(np.stack([ev(3, i) for i in range(4)]))

    def poly(k, g, s, w):
        v = plus(times(k, a), times(w, b))
        values = np.stack([ell(plus(v, times(j, n))) for j in range(4)], axis=1)
        return mm(values, table.T)

    polys = np.stack([poly(*row) for row in marks], axis=1)
    assert np.all(np.any(polys != 0, axis=2))
    ix = [i for i, p in enumerate(polys)
          if len(gcd(p[0], p[1])) > 1 and len(gcd(p[2], p[3])) > 1]
    assert len(ix) == 2736
    return n[ix], a[ix], b[ix], polys[ix]


def polar_test(n, a, b, polys, marks):
    beta = error(n, a, b, 0, 2, 0)
    chi = error(n, a, b, 1, 0, 0)
    zeta = error(n, a, b, 0, 1, 1)
    assert not np.any(zeta) and not np.any(error(n, a, b, 0, 3, 0))
    assert not np.any(error(n, a, b, 1, 1, 0))
    assert np.all((beta != 0) | (chi != 0))
    L = mm(np.stack([quadratic(n, a), beta, chi, zeta]).T, marks.T)
    assert np.all(np.any(L, axis=1))
    polar = times(2, error(n, a, b, 0, 1, 2))
    f = error(n, a, b, 0, 3, 1)
    h = error(n, a, b, 1, 1, 1)
    labels = np.array(list(map(support, n)))
    assert Counter(labels) == {'vTxy': 1296, 'vTx': 1296, 'Txy': 144}
    assert np.array_equal(polar != 0, labels == 'Txy')
    assert np.array_equal(times(f, chi) != times(h, beta), labels == 'vTxy')
    line = mm(np.stack([beta, chi]).T, marks[:, 1:3].T)
    proportional = np.all(times(marks[:, 0], line[:, :1]) == times(marks[0, 0], line), axis=1)
    assert not np.any(proportional & (polar != 0))
    # The last group admits the exchange of v and x after constant scaling.
    vx = labels == 'vTx'
    assert np.all(pw(n[vx], 6) == [1, 3, 1, 0])
    assert np.all(pw(b[vx], 6) == [4, 0, 4, 0])
    assert np.all(pw(a[vx], 6) == [0, 0, 0, 1])
    assert np.all(plus(times(n[vx, 0], b[vx, 2]), times(n[vx, 2], b[vx, 0])) == 0)
    for p in polys[vx]:
        for u, v in [(p[0], p[1]), (p[2], p[3])]:
            assert np.array_equal(u, v)
            assert len(gcd(u, times(np.arange(1, 4), u[1:]))) == 1
    return labels


def odd_test(z, k, s, n, a, b, labels, projection):
    # Project the odd coefficient, after deleting the two fifth-power
    # ends and dividing by k^2. Entry j is a functional on N_0^j.
    pieces = [np.zeros((len(n), 3*j+1), int) for j in range(4)]
    for h in range(3):
        degree = 6-2*h
        for i in range(1, degree, 2):
            for j in range(degree+1-i):
                if i == 5 or (i == 1 and j in (0, 5) and h == 0):
                    continue
                c = error(n, a, b, h, i, j)
                if j+h+i//2 < 2:
                    assert not np.any(c)
                    continue
                factor = mul(np.array([1]), *([k]*j+[s, k]*h+[z]*(i//2)))
                quotient = divide(factor, mul(k, k))
                m = degree-i-j
                weights = np.array([plus(*times(projection, mul(quotient, w)))
                                    for w in np.eye(3*m+1, dtype=int)])
                pieces[m] = plus(pieces[m], times(c[:, None], weights))
    d = np.array([1, 0, 4])
    remaining = np.ones(len(n), bool)
    for j, label in [(3, 'Txy'), (2, 'vTxy'), (1, ''), (0, 'vTx')]:
        # Check higher terms vanish identically on all cubics, then
        # test the leading homogeneous part on the two marked directions.
        basis = np.stack([mul(*([d]*j+[w])) for w in np.eye(j+1, dtype=int)])
        active = remaining & np.any(pieces[j], axis=1)
        detected = remaining & np.any(mm(pieces[j], basis.T), axis=1)
        assert np.array_equal(active, detected) and np.array_equal(active, labels == label)
        remaining &= ~active
    assert not np.any(remaining)


def main():
    record()
    rows = orientations()
    for z, b, k, marks in models():
        projection = mixed(z, b, k)
        n, a, odd, polys = marking(*rows, marks)
        labels = polar_test(n, a, odd, polys, marks)
        odd_test(z, k, mul(ST, divide(b, k)), n, a, odd, labels, projection)
        print('k', k.tolist(), 'mixed rank 3, combined odd rank 9, 2,736 marked frames.')
        print('Nonzero projected leading terms in degrees 3, 2, 0 for 144, 1296, 1296 frames.')


if __name__ == '__main__':
    main()
