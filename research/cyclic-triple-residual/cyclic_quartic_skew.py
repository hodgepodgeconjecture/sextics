"""Finite checks for the skew genus-two patterns. See cyclic-quartic-skew.md.

Binary forms are in increasing t-degree on s=1, including trailing zeros.
The flags use F_25 with lambda^2=3. The common theta factor of a skew
frame is left symbolic, so theta^2=lambda and theta^6=3 lambda.
"""
from collections import Counter

import numpy as np

from cyclic_quartic_double import ST, echelon, mul, power, rank, record, solve
from cyclic_quartic_odd import candidates, gram, split, value
from cyclic_quartic_radical import (coefficient, curve_matrix, dot, flags, inverse,
                                    neg, plus, pw, quadratic, times, total)
from cyclic_quartic_radical_lift import at_marks


def proportional(a, b):
    return rank(np.stack([a, b])) == 1 and np.any(a) and np.any(b)


def patterns():
    for row in candidates():
        if row[3] < 0:
            continue
        h = gram(row, row[3])
        if rank(h) == 2 and not np.array_equal(h.T, h):
            assert not np.any((h+h.T) % 5)
            yield split(row, h)


def tangent(data):
    z, l, p, v, g = data
    assert g[0, 1] and g[0, 1]+g[1, 0] == 5
    assert l[1] in (1, 4) and rank(np.stack([v, p, mul(ST, l)])) == 3
    vm, jm, zm = at_marks(z, p, v)
    assert len(zm) == 4 and np.all(zm)
    assert any(np.any(times(vm[i], jm) != times(vm, jm[i])) for i in range(4))
    matrix = curve_matrix(*data)
    r = rank(matrix)
    if r == 19:
        # V is the square of an axis times one simple factor of s^2+t^2.
        axes = ([1, 0], [0, 1])
        simple = ([1, 2], [1, 3])
        assert any(proportional(v, mul(a, a, q)) for a in axes for q in simple)
        assert np.all(vm)
        motions = np.column_stack([mul(p, a) for a in axes])
    else:
        assert r == 20 and proportional(v, power(l, 3))
        assert sum((vm == 0) & (jm == 0)) == 1
        motions = mul(p, l)[:, None]
    # Set delta V and the presentation coefficients of J to zero.
    # The change in the equation from delta B = p times a linear form
    # is canceled uniquely by changing the seven branch coefficients.
    dz = matrix[:, 17:24]
    db = matrix[:, 10:15] @ motions % 5
    assert rank(dz) == rank(np.c_[dz, db]) == 7
    assert rank(db) == 21-r and rank(np.c_[db, dz@z]) == 22-r
    # At fixed base coordinate the local change is dot B + l dot Z/(2z).
    # On Delta, z=-p. Test l dot Z + 2p dot B = 0 modulo the binary V
    # by homogeneous multiples, including the full multiplicity at infinity.
    rows = echelon(dz.T)[1]
    change = -solve(dz[rows])[0] @ db[rows] % 5
    assert not np.any((dz@change+db) % 5)
    multiples = np.column_stack([mul(v, x) for x in np.eye(5, dtype=int)])
    for b1, dz1 in zip(motions.T, change.T):
        error = (mul(l, dz1)+2*mul(p, b1)) % 5
        assert rank(np.c_[multiples, error]) == 5
    return r


def coefficients(n, a):
    beta = quadratic(n, a)
    delta = plus(times(4, total(times(pw(n, 3), pw(a, 3)))),
                 times(3, coefficient(n, a, [0, 1, 1, 1, 2, 3], 3)))
    chi, omega = [times(3, plus(coefficient(n, a, [0, 3, 3, 3], k),
                               coefficient(n, a, [1, 1, 1, 3], k))) for k in (0, 1)]
    return beta, chi, delta, omega


def support(n):
    return Counter(''.join(c for c, val in zip('vTxy', a) if val) for a in n)


def polar(n, a, b):
    return plus(quadratic(n, plus(a, b)), neg[quadratic(n, a)], neg[quadratic(n, b)])


def check_flags():
    n, f, g = flags()
    _, idx = np.unique(n, axis=0, return_index=True)
    n, f, g = n[idx], f[idx], g[idx]
    assert len(n) == 3276
    # All six isotropic directions in the Hermitian quotient. The line g
    # at infinity is nonisotropic.
    assert np.all(dot(f, g) == 0) and np.all(dot(g, g) != 0)
    lines = plus(f[:, None, :], times(np.arange(25)[None, :, None], g[:, None, :]))
    iso = dot(lines, lines) == 0
    assert np.all(iso.sum(axis=1) == 6)
    dirs = lines[iso].reshape(len(n), 6, 4)

    points = np.repeat(n, 6, axis=0)
    a = dirs.reshape(-1, 4)
    b = np.roll(dirs, 1, axis=1).reshape(-1, 4)
    assert np.all(dot(a, b) != 0)
    beta, chi, delta, omega = coefficients(points, a)
    zeta = polar(points, a, b)
    ell = plus(pw(points[:, 1], 3), times(points[:, 0], points[:, 2], points[:, 3]))
    low = (beta == 0) & (chi == 0)
    assert support(points[low]) == {'vx': 36, 'xy': 36, 'vTxy': 72}
    full = low & np.all(points != 0, axis=1)
    assert np.all(zeta[full] != 0) and np.all(ell[full] != 0)
    print('19,656 isotropic flags. The 144 with beta=chi=0 split as 36 vx, 36 xy, 72 full.')

    # Check identities of homogeneous polynomials in the entire quotient.
    pencil = np.ones(len(n), bool)
    zero = pencil.copy()
    for t in range(4):
        u = plus(f, times(t, g))
        beta, chi, delta, omega = coefficients(n, u)
        pencil &= times(beta, omega) == times(chi, delta)
        zero &= (beta == 0) & (chi == 0)
    assert support(n[zero]) == {'vx': 6, 'xy': 6}
    use = pencil & ~zero
    assert support(n[use]) == {'vy': 6, 'vTy': 6}
    i, j = np.where(np.eye(6, dtype=int) == 0)
    print('The pencil identity with nonzero L leaves 12 points and 360 ordered direction pairs.')
    return (np.repeat(n[use], len(i), axis=0),
            dirs[use][:, i].reshape(-1, 4), dirs[use][:, j].reshape(-1, 4))


def check_marks(data, frames):
    z, l, p, v, g = data
    k = next(k for k in range(1, 5)
             if not np.any((mul(p, p)-z-k*mul(v, v)) % 5))
    vm, jm, zm = at_marks(z, p, v)
    u2 = times(inverse[k], plus(jm, neg[times(2, zm)]))
    sm = np.array([value(mul(ST, l), t) for t in (1, 1, 4, 4)])
    n, a, b = frames
    h = dot(a, b)
    assert len(h) == 360 and np.all(h)
    beta, chi, _, _ = coefficients(n, a)
    gamma, zeta = quadratic(n, b), polar(n, a, b)
    # a_actual=theta*i*a, b_actual=theta*j*b, with theta^2=lambda (code 5).
    lam = 5
    assert pw(lam, 2) == 3 and pw(lam, 12) == 4
    i = np.arange(1, 25)[None, :]
    count = 0
    for sign in (1, 4):
        j = times(sign, g[0, 1], inverse[times(pw(lam, 3), pw(i, 5), h[:, None])])
        assert np.all(times(pw(lam, 3), pw(j, 5), i, dot(b, a)[:, None]) == times(sign, g[1, 0]))
        co = (times(lam, beta[:, None], i, i), times(lam, gamma[:, None], j, j),
              times(lam, zeta[:, None], i, j), times(sign, chi[:, None]))
        marked = plus(*(times(c[:, :, None], w) for c, w in zip(co, (u2, jm, vm, sm))))
        assert np.all(np.any(marked, axis=2))
        count += j.size
    return count


def main():
    record()
    data = list(patterns())
    counts = Counter(tangent(t) for t in data)
    assert counts == {19: 8, 20: 4}
    print('Extra branch motions span the tangent excess in all 8 double-plus-simple and 4 triple cases.')
    print('The fixed-coordinate changes are twice the coefficient changes along every divisor.')
    frames = check_flags()
    count = sum(check_marks(t, frames) for t in data)
    assert count == 207360
    print('None of the 207,360 signed pencil tests vanishes at all four marks.')


if __name__ == '__main__':
    main()
