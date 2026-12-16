"""Two-parameter lifts mod 25, and a necessary next equation at the divisor.

F_625 is F_25[theta]/(theta^2-lambda), lambda^2=3. The code of a+b*theta
is code(a)+25*code(b), with code(c+d*lambda)=c+5*d.
"""
from itertools import product
from math import comb

import numpy as np
import sympy as sp

from cyclic_quartic_double import D, ST, mul as binary, echelon, rank, solve
from cyclic_quartic_double_unitary import add, prod
from cyclic_quartic_odd import candidates, gram, split, value
from cyclic_quartic_radical import curve_matrix


def tables():
    i = np.arange(625)
    a, b = i % 25, i//25
    u, v = a[:, None], b[:, None]
    plus = add[u, a]+25*add[v, b]
    times = add[prod[u, a], prod[5, prod[v, b]]]+25*add[prod[u, b], prod[v, a]]
    assert np.all(np.any(times[1:] == 1, axis=1))
    return plus, times


ADD, MUL = tables()
NEG, INV = np.argmax(ADD == 0, axis=1), np.argmax(MUL == 1, axis=1)


def plus(*args):
    x = args[0]
    for y in args[1:]:
        x = ADD[x, y]
    return x


def times(*args):
    x = args[0]
    for y in args[1:]:
        x = MUL[x, y]
    return x


def power(x, n):
    return times(*([x]*n))


def conv(x, y):
    n = np.zeros(len(x)+len(y)-1, int)
    for i, c in enumerate(x):
        n[i:i+len(y)] = plus(n[i:i+len(y)], times(c, y))
    return n


def rem(f, v):
    y = f.copy()
    for i in range(len(y)-1, 2, -1):
        y[i-3:i+1] = plus(y[i-3:i+1], NEG[times(y[i], INV[v[3]], v)])
    return y[:3]


def base_error(z, l, p, v, g):
    # Use the lift Z=p^2-kappa*V^2 to retain the common divisor.
    k = next(k for k in range(1, 5)
             if not np.any((binary(p, p)-z-k*binary(v, v)) % 5))
    zz = (np.convolve(p, p)-k*np.convolve(v, v)) % 25
    out = [np.zeros(19, int), np.zeros(16, int)]

    def pow25(f, n):
        r = np.array([1])
        for _ in range(n):
            r = np.convolve(r, f) % 25
        return r

    def term(coef, n):
        for j in range(n+1):
            a = comb(n, j)*np.convolve(pow25(p, n-j), pow25(zz, j//2))
            out[j % 2] += np.convolve(coef, a)

    out[0] += int(g[0, 0])*pow25(v, 6)
    term(g[1, 1:2], 6)
    term(-np.convolve(D, pow25(l, 3)), 3)
    e = np.hstack(out) % 25
    assert not np.any(e % 5)
    return e//5


class Projection:
    def __init__(self, row):
        h = gram(row, row[3])
        z, l, p, v, g = split(row, h)
        self.data = z, l, p, v, g
        self.z = z
        self.V = np.r_[v, 0]
        self.J = np.r_[p, 1]
        self.R = np.r_[binary(ST, l, p), binary(ST, l)]
        mat = curve_matrix(*self.data)
        assert rank(mat) == 21
        dual = solve(mat[:, echelon(mat)[1]].T)[1].T
        basis = np.eye(23, dtype=int)
        w = np.stack([self.mult(self.J, self.J, e) for e in basis], axis=1)
        assert rank(w) == 23 and rank(np.c_[w, mat]) == 23
        self.proj = dual[echelon((dual@w).T)[1]]
        assert self.proj.shape == (2, 35)
        self.err = base_error(*self.data)
        assert rank(np.c_[w, self.err]) == 23
        for i in range(7):
            f = self.mult(*([self.V]*(6-i)+[self.J]*i))
            assert not np.any(dual@f % 5)

    def mult(self, *args):
        # A section of pi^*O(n) has n+1 even and n-2 odd coefficients.
        def parts(f):
            return np.split(f, [(len(f)+3)//2])

        x, y = parts(args[0])
        for f in args[1:]:
            a, b = parts(f)
            x, y = (plus(conv(x, a), conv(self.z, conv(y, b))),
                    plus(conv(x, b), conv(y, a)))
        return np.r_[x, y]

    def test(self, *args):
        v = self.mult(*args)
        return plus(*(times(self.proj[:, i], x) for i, x in enumerate(v)))

    def obstruction(self, n, t, y, eta=2, sign=1):
        # v=N, x=eta*N. The remaining two rows are in the V,J pencil.
        r = times(sign, self.R)
        return plus(times(sign, self.proj@self.err % 5),
                    times(3, eta, self.test(n, n, t, t, t, y)),
                    times(3, self.test(r, t, t, t, y)),
                    times(3, self.test(r, n, y, y, y)),
                    times(3, eta, self.test(r, r, n, y)))


def at_marks(z, p, v):
    marks = []
    for t in [1, 4]:
        for w in np.flatnonzero(np.diag(prod) == value(z, t)):
            marks.append([value(v, t), plus(value(p, t), w), w])
    return np.array(marks).T


D2 = binary([1, 0, -1], [1, 0, -1])


def example():
    row = np.array([40112, 6, 113, 2, 1, 3, 0, 0, 1, 3, 0, 0])
    a = Projection(row)
    z, l, p, v, g = a.data
    assert np.array_equal(g, np.diag([1, 2])) and np.array_equal(l, [1, 1])
    q = sp.Symbol('q')
    assert sp.Poly(sum(int(c)*q**i for i, c in enumerate(v)), q, modulus=5).is_irreducible
    t = times(2, plus(times(8, a.V), a.J))
    y = times(5, plus(a.V, times(14, a.J)))
    assert np.array_equal(plus(a.mult(*([t]*6)), a.mult(*([y]*6))),
                          plus(a.mult(*([a.V]*6)), times(2, a.mult(*([a.J]*6)))))
    vm, jm, zm = at_marks(z, p, v)
    tm = times(2, plus(times(8, vm), jm))
    ym = times(5, plus(vm, times(14, jm)))

    def section(i, j):
        return np.array([plus(19, i), plus(17, j), NEG[i], NEG[j], 3])

    def obs(i, j):
        return a.obstruction(section(i, j), t, y)

    target = rem(binary(p, (binary(ST, ST)-3*D2) % 5), v)
    assert np.array_equal(target, [1, 2, 4])
    for i, j in [(356, 359), (406, 409)]:
        n = section(i, j)
        nm = plus(n[0], n[2], times(plus(n[1], n[3]), [1, 1, 4, 4]), times(n[4], zm))
        assert np.all(nm != 0) and np.all(ym != 0)
        assert not np.any(plus(power(tm, 3), times(2, nm, nm, ym)))
        assert not np.any(obs(i, j))
        u = times(3, plus(obs(plus(i, 1), j), NEG[obs(plus(i, 4), j)]))
        w = times(3, plus(obs(i, plus(j, 1)), NEG[obs(i, plus(j, 4))]))
        assert times(u[0], w[1]) != times(u[1], w[0])
        r = rem(conv(plus(n[:4], NEG[times(n[4], p)]), D2), v)
        assert np.any(times(target, r[0]) != times(r, target[0]))
    print('Both conjugate seeds pass at 25 with rank two and fail at 125.')


def joint_test(a, k, h, x6, n):
    # N=scale*n, T=mu*(kV+J), y=xi*(V+hJ). The sign accounts
    # for the two quartic signs after possibly changing z to -z.
    v, j, r = a.V, a.J, a.R
    t = plus(times(k, v), j)
    y = plus(v, times(h, j))
    cols = [a.test(n, n, t, t, t, y), a.test(r, t, t, t, y),
            a.test(r, n, y, y, y), a.test(r, r, n, y)]
    g = a.data[-1]
    for sign in [1, 4]:
        mu, xi, eta = np.indices([25]*3).reshape(3, -1)
        ok = ((power(mu, 6) == times(sign, x6, INV[power(k, 6)]))
              & (power(xi, 6) == times(sign, plus(g[0, 0], NEG[x6])))
              & (power(eta, 6) == 4))
        mu, xi, eta = mu[ok], xi[ok], eta[ok]
        assert len(mu) == 216
        assert np.all(plus(power(times(mu, k), 6), power(xi, 6)) == times(sign, g[0, 0]))
        assert np.all(plus(power(mu, 6), power(times(xi, h), 6)) == times(sign, g[1, 1]))
        assert not np.any(plus(times(power(mu, 6), k), times(power(xi, 6), power(h, 5))))
        sq = times(NEG[power(mu, 3)], INV[times(eta, xi)])
        ids, scale = np.where(sq[:, None] == np.diag(MUL))
        assert len(ids) == 432
        mu, xi, eta = mu[ids], xi[ids], eta[ids]
        scalars = [times(eta, scale, scale, power(mu, 3), xi), times(sign, power(mu, 3), xi),
                   times(sign, scale, power(xi, 3)), times(eta, scale, xi)]
        test = plus(times(sign, a.proj@a.err % 5),
                    *(times(3, x[:, None], c) for x, c in zip(scalars, cols)))
        assert not np.any(np.all(test == 0, axis=1))


def exceptional(row):
    a = Projection(row)
    z, l, p, v, g = a.data
    vm, jm, zm = at_marks(z, p, v)
    if not np.all(vm):
        # One simple root of V at a mark, with its other two
        # roots off the marks. The cover is unramified over all three.
        q = sp.Symbol('q')
        def pol(f):
            return sp.Poly(sum(int(c)*q**i for i, c in enumerate(f)), q, modulus=5)
        assert v[-1] and pol(v).is_sqf and pol(v).gcd(pol(z)).degree() == 0
        assert pol(v).gcd(pol([1, 0, -1])).degree() == 1
        assert pol(v).gcd(pol(binary(D, l))).degree() == 0
        return 0
    assert v[-1]
    q = sp.Symbol('q')
    assert sp.Poly(sum(int(c)*q**i for i, c in enumerate(v)), q, modulus=5).is_irreducible
    seen = 0
    for k in range(26):
        # k=25 means T parallel to V. This also tests the second
        # exceptional support, with the other two rows interchanged.
        if k == 25:
            tm, ym = vm, jm
        else:
            if plus(times(power(k, 6), g[1, 1]), g[0, 0]) == 0:
                continue
            h = NEG[times(power(k, 5), g[1, 1], INV[g[0, 0]])]
            tm = plus(times(k, vm), jm)
            ym = plus(vm, times(h, jm))
        assert not np.any((tm == 0) & (ym == 0))
        if np.any(ym == 0):
            continue
        roots = [np.flatnonzero(np.diag(MUL) == x) for x in times(power(tm, 3), INV[ym])]
        assert all(len(r) for r in roots)
        for vals in product(*roots):
            r = times(plus(vals[0], NEG[vals[1]]), INV[times(2, zm[0])])
            if r != times(plus(vals[2], NEG[vals[3]]), INV[times(2, zm[2])]):
                continue
            seen += 1
            assert k not in (0, 25)
            vals = plus(vals, NEG[times(r, jm)])
            u = np.array([times(3, plus(vals[0], vals[2])), times(3, plus(vals[0], NEG[vals[2]])), 0, 0])
            x6 = times(power(k, 6), INV[plus(times(power(k, 6), INV[g[0, 0]]), INV[g[1, 1]])])
            target = rem(conv(p, plus(binary(ST, ST), NEG[times(x6, INV[times(3, g[0, 0])], D2)])), v)
            c = [np.array([1, 0, 4, 0]), np.array([0, 1, 0, 4])]
            mat = np.stack([rem(conv(D2, f), v) for f in c]+[target], axis=1)
            assert rank(mat) == 3
            inv = solve(mat)[0]
            rhs = rem(conv(D2, u), v)
            ans = plus(*(times(inv[:, i], rhs[i]) for i in range(3)))
            if not ans[2]:
                continue
            n = plus(np.r_[u, 0], times(r, a.J), NEG[times(ans[0], np.r_[c[0], 0])],
                     NEG[times(ans[1], np.r_[c[1], 0])])
            joint_test(a, k, h, x6, n)
    assert seen == 4
    return 1


if __name__ == '__main__':
    example()
    cases = 0
    for row in candidates():
        if row[3] >= 0:
            h = gram(row, row[3])
            if rank(h) == 2 and np.array_equal(h, h.T):
                cases += exceptional(row)
    assert cases == 8
    print('All exceptional flags excluded on the eight symmetric patterns away from the marks.')
