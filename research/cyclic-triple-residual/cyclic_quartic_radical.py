"""Tangent and divided tests after the common degree-three divisor."""
from collections import Counter
from itertools import combinations, product

import numpy as np

from cyclic_quartic_double import D, ST, mul, power, rank
from cyclic_quartic_double_unitary import add, prod, neg, total, mm, red
from cyclic_quartic_odd import candidates, gram, split, value


def curve_matrix(z, l, p, v, g):
    # Pair arrays represent a + b z_real with z_real^2 = z.
    def base(f):
        return (f, np.zeros(max(0, len(f)-3), int))

    def linear(*terms):
        return [sum(k*r[i] for k, r in terms) % 5 for i in range(2)]

    def times(*fs):
        x, y = fs[0]
        for a, b in fs[1:]:
            u = mul(x, a)
            if len(y) and len(b):
                u = (u+mul(z, y, b)) % 5
            w = np.zeros(len(u)-3, int)
            if len(b):
                w += mul(x, b)
            if len(y):
                w += mul(y, a)
            x, y = u, w % 5
        return x, y

    def cols(grad, n):
        for unit in np.eye(n+1, dtype=int):
            yield np.hstack(times(grad, base(unit)))
        for unit in np.eye(n-2, dtype=int):
            yield np.hstack(times(grad, [np.zeros(n+1, int), unit]))

    V, J = base(v), [p, np.array([1])]
    B = times(base(l), J)
    V5, J5 = times(*([V]*5)), times(*([J]*5))
    a, b, c, d = g.ravel()
    grads = [linear((a, V5), (c, J5)), linear((b, V5), (d, J5)),
             linear((2, times(base(D), B, B)))]
    ans = []
    for n, grad in zip([3, 3, 4], grads):
        ans.extend(cols(grad, n))

    # Vary Z in J^5, J^6 and J^3 using J = p + z_real.
    j5z = [np.zeros(10, int), 2*z % 5]
    j6z = [3*power(z, 2) % 5, 2*mul(p, z) % 5]
    j3z = [3*p % 5, np.ones(1, int)]
    dz = linear((d, j6z), (c, times(j5z, V)), (-1, times(base(mul(D, power(l, 3))), j3z)))
    for unit in np.eye(7, dtype=int):
        ans.append(np.hstack(times(dz, base(unit))))

    # Picard tangent via the positive part of t^(-i) z_real times the
    # weighted Euler vector. Before truncation the full product is zero.
    for shift in (1, 2):
        col = np.zeros(41, int)
        for wt, grad, f in zip([1, 1, 2], grads, [V, J, B]):
            h = times(f, [np.zeros(4, int), np.ones(1, int)])
            r = [np.pad(y[shift:], (0, shift)) for y in h]
            col += wt*np.hstack(times(r, grad))
        col %= 5
        assert not np.any(col[19:22]) and not np.any(col[38:])
        ans.append(np.r_[col[:19], col[22:38]])
    mat = np.array(ans).T
    assert mat.shape == (35, 26)
    return mat


# F_25 arithmetic, using lambda^2 = 3.
inverse = np.argmax(prod == 1, axis=1)


def times(*args):
    x = args[0]
    for y in args[1:]:
        x = prod[x, y]
    return x


def plus(*args):
    x = args[0]
    for y in args[1:]:
        x = add[x, y]
    return x


def pw(x, n):
    return times(*([x]*n))


def dot(x, y):
    return total(times(pw(x, 5), y))


def flags():
    points = np.indices([25]*4).reshape(4, -1).T
    first = points[np.arange(len(points)), np.argmax(points != 0, axis=1)]
    n = points[(dot(points, points) == 0) & (first == 1)]
    assert len(n) == 3276
    # Set the first pivot to zero modulo n. Solve the tangent equation
    # at the second nonzero coordinate, leaving a two-coordinate quotient.
    ix = np.argmax(n != 0, axis=1)
    iy = np.argmax((n != 0) & (np.arange(4) != ix[:, None]), axis=1)
    free = np.nonzero((np.arange(4) != ix[:, None]) & (np.arange(4) != iy[:, None]))
    free = free[1].reshape(-1, 2)
    r = np.arange(len(n))

    def make(j):
        w = np.zeros_like(n)
        w[r, free[:, j]] = 1
        w[r, iy] = neg[times(pw(n[r, free[:, j]], 5), inverse[pw(n[r, iy], 5)])]
        return w

    f, g = make(0), make(1)
    lines = np.concatenate([add[f[:, None, :], prod[np.arange(25)[None, :, None],
                                                    g[:, None, :]]], g[:, None, :]], axis=1)
    i, j = np.where(dot(lines, lines) != 0)
    a = lines[i, j]
    n = n[i]
    assert np.all(dot(n, a) == 0) and len(n) == 65520
    # An orthogonal complement in the quotient.
    h = np.where((j == 25)[:, None], f[i], g[i])
    b = add[h, neg[times(dot(a, h)[:, None], inverse[dot(a, a)][:, None], a)]]
    assert np.all(dot(b, b) != 0) and np.all(dot(n, b) == 0) and np.all(dot(a, b) == 0)
    return n, a, b


def coefficient(n, a, pos, k):
    return plus(*(times(*[(a if j in mask else n)[:, i] for j, i in enumerate(pos)])
                  for mask in combinations(range(len(pos)), k)))


def quadratic(n, a):
    return times(3, plus(total(times(pw(n, 4), pw(a, 2))),
                         coefficient(n, a, [0, 1, 1, 1, 2, 3], 2)))


def filter_flags():
    n, a, b = flags()
    beta = quadratic(n, a)
    delta = plus(times(4, total(times(pw(n, 3), pw(a, 3)))),
                 times(3, coefficient(n, a, [0, 1, 1, 1, 2, 3], 3)))
    chi, omega = [times(3, plus(coefficient(n, a, [0, 3, 3, 3], k),
                               coefficient(n, a, [1, 1, 1, 3], k))) for k in (0, 1)]
    zeta = plus(quadratic(n, add[a, b]), neg[beta], neg[quadratic(n, b)])
    primary = (beta != 0) | (chi != 0)
    secondary = (delta != 0) | (omega != 0)
    regular = primary & (times(beta, omega) == times(chi, delta))
    middle = ~primary & secondary & (zeta != 0)
    exceptional = ~primary & ~secondary & (zeta == 0)
    assert [int(sum(q)) for q in (regular, middle, exceptional)] == [3180, 222, 126]
    assert Counter(tuple(i != 0) for i in n[exceptional]) == {
        (True, False, True, False): 120, (False, False, True, True): 6}
    assert np.all(a[exceptional & (n[:, 3] != 0)] == [0, 1, 0, 0])
    print('Of 65,520 flags, 3,180 + 222 + 126 pass the necessary local tests.')
    return [x[regular] for x in (n, a, b, beta, quadratic(n, b), chi, zeta)]


def scalar_test():
    # V, J = p+2z_real and B = 3(s+t)J for the example. Check the
    # equations at all four marks, with arbitrary algebraic N.
    v = np.array([1, 3, 1, 2])
    p = np.array([1, 3, 0, 0])
    z = np.array([2, 2, 4, 0, 4, 2, 2])
    l = np.array([1, 1])
    row = np.array([40112, 6, 113, 2, 1, 3, 0, 0, 1, 3, 0, 0])
    zz, ll, pp, vv, gg = split(row, gram(row, 2))
    assert np.array_equal(zz, z) and np.array_equal(ll, l) and np.array_equal(vv, v)
    assert np.array_equal(pp, 3*p % 5) and np.array_equal(gg, np.diag([1, 2]))
    assert rank(np.column_stack([np.pad(v, (i, 2-i)) for i in range(3)]
                                + [np.pad(mul(ST, l), (i, 2-i)) for i in range(3)])) == 6
    marks = []
    for t in [1, 4]:
        for w in np.flatnonzero(np.diag(prod) == value(z, t)):
            marks.append([3*value(mul(ST, l), t) % 5, value(v, t), add[value(p, t), prod[2, w]]])
    r, v, j = np.array(marks).T

    def norm(n):
        return np.flatnonzero(pw(np.arange(25), 6) == n)

    def roots(m):
        # m is nonzero. Use the basis 1, sqrt(lambda) over F_25.
        assert m and not np.any(np.diag(prod) == 5)
        out = [(0, 0)]
        for t in range(1, 25):
            if prod[t, t] == m:
                out.append((t, 0))
            if times(5, t, t) == m:
                out.append((0, t))
        assert len(out) == 3
        return out

    count = 0
    for mu, xi, eta in product(norm(1), norm(3), norm(4)):
        count += 1
        u = prod[xi, mu]
        options = [roots(m) for m in neg[times(eta, u, v, j)]]
        values = np.array(list(product(*options))).transpose(1, 0, 2).copy()
        assert values.shape == (4, 81, 2)
        # N = alpha*(r + mu*xi*V) + mu*eta^2*V + gamma*J.
        mat = np.stack([add[r, prod[u, v]], j], axis=1)
        ids = red(mat.T)[1]
        assert len(ids) == 2
        inv = red(np.c_[mat[ids], np.eye(2, dtype=int)])[0][:, 2:]
        values[:, :, 0] = add[values[:, :, 0], neg[times(mu, eta, eta, v)[:, None]]]
        guess = mm(inv, values[ids].reshape(2, -1))
        matches = np.all(mm(mat, guess).reshape(4, 81, 2) == values, axis=(0, 2))
        assert not np.any(matches & np.any(guess.reshape(2, 81, 2)[0], axis=1))
    assert count == 216
    print('All 216 scalar choices fail with the marks restored.')


def main():
    counts = Counter()
    for row in candidates():
        if row[3] < 0:
            continue
        h = gram(row, row[3])
        if rank(h) == 2:
            counts[np.array_equal(h, h.T), rank(curve_matrix(*split(row, h)))] += 1
    assert counts == {(True, 21): 12, (False, 19): 8, (False, 20): 4}
    print('Unmarked ranks before the five transverse columns', counts)
    filter_flags()
    scalar_test()


if __name__ == '__main__':
    main()
