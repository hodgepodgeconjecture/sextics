"""Full rank with even B and arbitrary marking cubic relative to the reflection.

See cyclic-quartic-full.md. Run from the repository root with C++17 available.
Finite-field codes a + 5*b represent a + b*lambda, lambda^2 = 3. All forms are
in ascending t-degree on s = 1, retaining coefficients at infinity.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from cyclic_quartic_double import D, record
from cyclic_quartic_double_unitary import (add, jac, mm, neg, prod, red, times as mul,
                                          total, twist_three)
from cyclic_quartic_exchanges import factor, pairs
from cyclic_quartic_radical import plus, pw, times


def inv(a):
    n = len(a)
    e, p = red(np.c_[a, np.eye(n, dtype=int)])
    assert p == list(range(n))
    return e[:, n:]


def ker(a):
    e, p = red(a)
    q = [i for i in range(a.shape[1]) if i not in p]
    out = np.zeros((len(q), a.shape[1]), int)
    out[:, q] = np.eye(len(q), dtype=int)
    out[:, p] = neg[e[:len(p), q].T]
    assert not np.any(mm(out, a.T))
    return out


def solve_unique(m, r):
    a, p = red(np.c_[m, r])
    assert p == list(range(m.shape[1]))
    return a[:len(p), -1]


def rank25(a):
    return len(red(a)[1])


def orbit(row):
    for sign, switch in product(range(2), repeat=2):
        z, b, _ = row
        if switch:
            z, b = z[::-1], b[::-1]
        z, b = [x*(-1)**(sign*np.arange(len(x))) % 5 for x in (z, b)]
        u = pow(int(b[np.flatnonzero(b)[0]]), -1, 5)
        yield tuple(np.r_[z, b]*u % 5)


def representatives(data):
    index = {tuple(np.r_[z, b]): i for i, (z, b, _) in enumerate(data)}
    assert len(index) == 30
    reps = []
    covered = set()
    for i, row in enumerate(data):
        q = {index[k] for k in orbit(row)}
        if i == min(q):
            assert not (covered & q)
            reps.append(i)
            covered.update(q)
    assert len(covered) == 30 and len(reps) == 12
    return reps


def ev(n, x):
    return x**np.arange(n+1) % 5


def unmarked(z, b, g, factorization=factor):
    p = factorization(g)
    assert np.array_equal(mm(pw(p.T, 5), p), g)
    # jac uses the degree list for six variables. Discard the unused H block.
    grad = [*(mul(*[v]*5) for v in p), prod[4, mul(z, z)],
            prod[2, mul(D, b, b)], np.zeros(12, int)]
    j = jac([grad], 0)[:, :24]
    x = twist_three(j, [*p, z, b])
    fixed = np.eye(24, dtype=int)[19+np.flatnonzero(b)[0]]
    even = np.vstack([prod[2, j], fixed])
    assert rank25(even) == 20 and rank25(x) == 11
    return p, even, prod[2, x]


def prepare(k, even, odd, z):
    """Put the two marked vectors first in a basis for the even three-space."""
    a, d = mm(np.vstack([ev(3, 1), ev(3, 4)]), k.T)
    count = rank25(np.vstack([a, d]))
    assert count in (1, 2) and np.any(a) and np.any(d)
    basis = [a, d][:count]
    for e in np.eye(3, dtype=int):
        if rank25(np.stack(basis+[e])) > len(basis):
            basis.append(e)
    y = np.array(basis).T
    gram = mm(pw(y.T, 5), y)
    co = mm(inv(y), k)
    assert np.array_equal(gram, pw(gram.T, 5))
    assert np.array_equal(mm(y, co), k)
    grid = np.ones((16, 16), int)
    for i in range(1, 16):
        grid[:, i] = prod[grid[:, i-1], np.arange(16)]
    proj = mm(ker(odd.T), inv(grid))
    assert not np.any(mm(mm(proj, grid), odd))
    tangent = ker(even)
    assert len(tangent) == 4
    change = []
    for t in (1, 4):
        for v in tangent:
            deriv = total(prod[v[:12].reshape(3, 4), ev(3, t)])
            dz = total(prod[v[12:19], ev(6, t)])
            change.append(np.r_[mm(inv(y), deriv[:, None]).ravel(), dz])
    return count, gram, co, proj, np.array(change), inv(y)


class Poly:
    """Polynomial over (Z/125)[lambda]/(lambda^2-3)."""

    def __init__(self, a, b=0):
        self.a = np.atleast_1d(a) % 125
        self.b = np.broadcast_to(b, self.a.shape) % 125

    def __mul__(self, y):
        if not isinstance(y, Poly):
            return Poly(self.a*int(y), self.b*int(y))
        f = np.convolve
        return Poly(f(self.a, y.a)+3*f(self.b, y.b), f(self.b, y.a)+f(self.a, y.b))

    __rmul__ = __mul__

    def __add__(self, y):
        if not isinstance(y, Poly):
            y = Poly(y)

        def sum_coeffs(a, b):
            if len(b) > len(a):
                a, b = b, a
            v = a.copy()
            v[:len(b)] += b
            return v

        return Poly(sum_coeffs(self.a, y.a), sum_coeffs(self.b, y.b))

    __radd__ = __add__

    def __pow__(self, n):
        if n == 1:
            return self
        if n % 2 == 0:
            return (self*self)**(n//2)
        return self*(self**(n-1))

    def shift(self, i):
        if len(self.a) <= i:
            return Poly(0)
        return Poly(self.a[i:], self.b[i:])

    def code(self, factor=1, n=None):
        assert not np.any(self.a % factor) and not np.any(self.b % factor)
        v = (self.a//factor % 5)+5*(self.b//factor % 5)
        if n is None:
            return v
        assert not np.any(v[n:])
        return np.pad(v[:n], (0, max(n-len(v), 0)))

    def value_at_mark(self, t):
        return Poly(sum(self.a[::2])+t*sum(self.a[1::2]),
                    sum(self.b[::2])+t*sum(self.b[1::2]))


def up(x):
    x = np.asarray(x)
    return Poly(x % 5, x//5)


def pair_ring(branch):
    class Pair:
        """Even plus odd times z. Work over the branch sextic of this evaluation."""

        def __init__(self, a, b=0):
            self.a = a if isinstance(a, Poly) else Poly(a)
            self.b = b if isinstance(b, Poly) else Poly(b)

        def __add__(self, y):
            if not isinstance(y, Pair):
                y = Pair(y)
            return Pair(self.a+y.a, self.b+y.b)

        __radd__ = __add__

        def __mul__(self, y):
            if not isinstance(y, Pair):
                return Pair(self.a*y, self.b*y)
            return Pair(self.a*y.a+self.b*y.b*branch, self.a*y.b+self.b*y.a)

        __rmul__ = __mul__

        def __pow__(self, n):
            return self if n == 1 else self*(self**(n-1))

        def shift(self, n):
            return Pair(self.a.shift(n), self.b.shift(n))

    return Pair


def glue(y, twist):
    # twist is t^2 times the exponent of the gluing multiplier.
    # 63 is 1/2 mod 125. Taking nonnegative powers gives the finite chart.
    u = (twist*y).shift(2)
    return y+u+(twist*u).shift(2)+(-63)*(twist*twist*y).shift(4)


def quotient(f):
    # f/(1-t^2) in the residue field. Only H modulo five is needed.
    x = f.code()
    for j in range(2, len(x)):
        x[j] = add[x[j], x[j-2]]
    assert not np.any(x[-2:])
    return up(x[:-2])


def equation(data, frame, k, alpha, beta, even_change, odd_change):
    z, b, _ = data
    dk, dz, db = even_change[:12].reshape(3, 4), even_change[12:19], even_change[19:]
    u = odd_change
    Pair = pair_ring(up(z)+5*up(dz))
    sections = [Pair(up(y)+5*up(inc), 5*up(a)) for y, inc, a in zip(k, dk, u[:3])]
    # The twisted column for Z is twice the change in the difference row.
    sections.append(Pair(5*up(times(3, u[3:7])), 1))
    twist = Pair(0, 5*up(u[9:][::-1]))
    sections = [glue(y, twist) for y in sections]
    rows = [sum(y*up(c) for y, c in zip(sections, row)) for row in frame]
    v, t, x, y = rows
    big = glue(Pair(up(b)+5*up(db), 5*up(u[7:9])), 2*twist)
    st = Poly([0, 1])
    r = big*st
    ell = t**3+v*x*y
    marks = np.array([f.value_at_mark(i).code(5)[0] for i in (1, -1) for f in (ell.a, ell.b)])
    h = Pair(quotient(ell.a), quotient(ell.b))
    # Taking the 25th power lifts each phase to a sixth root modulo 125.
    a, b1 = up(alpha)**25, up(beta)**25
    c = b1**3*a**5
    # Seven times the sextic equation, with 25/7 = 25 * 3 mod 125.
    err = (sum(w**6 for w in rows)+big**3*Poly(-D))*7
    err += 5*(v*t**3*x*y+r*(v*y**3*a+t**3*y*b1)+r**2*x*y*c)+25*3*h**2*st**2
    return err, marks


def lift_test(data, matrices, y_inv, row):
    r, a, h = row[:3]
    m = row[3:].reshape(4, 4).T
    k, even, odd = matrices
    frame = np.c_[mm(m[:, 1:], y_inv), m[:, 0]]
    assert np.array_equal(mm(pw(frame.T, 5), frame), np.diag([1, 1, 1, 3]))
    err, _ = equation(data, frame, k, a, h, np.zeros(24, int), np.zeros(11, int))
    u = solve_unique(odd, neg[err.b.code(5, 16)])
    assert np.any(u[9:])  # both Picard columns retained throughout
    piv = red(even)[1]
    lift = np.zeros(24, int)
    lift[piv] = solve_unique(even[:, piv], np.r_[neg[err.a.code(5, 19)], 0])
    tangent = ker(even)
    obstruction = ker(odd.T)

    def conditions(delta):
        error, marks = equation(data, frame, k, a, h, delta, u)
        error.a.code(25, 19)  # the even equation holds through 25
        residual = error.b.code(25, 16)
        return np.r_[marks, mm(obstruction, residual[:, None]).ravel()]

    base = conditions(lift)
    cols = np.stack([plus(conditions(plus(lift, i)), neg[base]) for i in tangent]).T
    assert rank25(cols[:4]) == r
    assert rank25(cols[4:]) == 4
    assert rank25(np.c_[cols[4:], base[4:]]) == 5
    assert np.array_equal(conditions(plus(lift, *tangent)), plus(base, *cols.T))
    return rank25(np.c_[cols[:4], base[:4]]) == r


def main():
    record()
    data = list(pairs())
    matrices = [unmarked(*row) for row in data]
    ranks = np.zeros(5, int)
    passing = np.zeros(5, int)
    lifts = Counter()
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'full')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra',
                        str(Path(__file__).with_suffix('.cpp')), '-o', exe], check=True)
        for i in representatives(data):
            z, b, _ = data[i]
            k, even, odd = matrices[i]
            n, gram, co, proj, change, y_inv = prepare(k, even, odd, z)
            inputs = np.hstack([n, z, b, gram.ravel(), co.ravel(), proj.ravel(), change.ravel()])
            result = subprocess.run([exe], input=' '.join(map(str, inputs)), text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
            stats = np.fromstring(result.stderr, sep=' ', dtype=int)
            assert len(stats) == 11 and stats[0] == 406
            ranks += stats[1:6]
            passing += stats[6:]
            rows = np.fromstring(result.stdout, sep=' ', dtype=int).reshape(-1, 19)
            assert len(rows) == len(np.unique(rows, axis=0))
            assert np.array_equal(np.bincount(rows[:, 0], minlength=5), stats[6:])
            print(''.join(map(str, z)), ''.join(map(str, b)), sum(stats[1:6]), len(rows))
            for row in rows:
                ok = lift_test(data[i], matrices[i], y_inv, row)
                lifts[i, int(row[0]), ok] += 1
    assert ranks.tolist() == [12, 4812, 97800, 88848, 1155228]
    assert passing.tolist() == [0, 8, 32, 0, 20]
    assert lifts == {(0, 4, True): 20, (0, 2, False): 8, (18, 2, False): 24, (19, 1, False): 8}
    print('1,346,700 marked frames modulo diagonal phases. 48,481,200 phase tests.')
    print('60 pass the first odd obstruction. 20 satisfy the marked chart through 25.')
    print('All 60 have ranks 4 and 5 in the second odd test. None lifts through 125.')


if __name__ == '__main__':
    main()
