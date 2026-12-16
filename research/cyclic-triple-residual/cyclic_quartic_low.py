"""Rank-three even-B double covers. See cyclic-quartic-low.md.

Run from the repository root. The full-rank helper enumerates frames, here
with the third even cubic zero. Compute the projected odd error and its
differential independently in coefficient coordinates on all survivors.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from cyclic_quartic_double import D, ST, record
from cyclic_quartic_double_unitary import jac, mm, neg, prod, red, times as mul, twist_three
from cyclic_quartic_exchanges import factor, pairs
from cyclic_quartic_full import ev, inv, ker, rank25, up
from cyclic_quartic_radical import inverse, plus, pw, times


def prepare(z, b, g, factorization=factor):
    k = np.vstack([factorization(g), np.zeros(4, int)])
    grad = [*(mul(*[v]*5) for v in k), prod[4, mul(z, z)],
            prod[2, mul(D, b, b)], np.zeros(12, int)]
    j = jac([grad], 0)[:, :24]
    odd = twist_three(j, [*k, z, b])
    # The fifth powers enlarge the 10-dimensional image to a 12-space.
    full = np.c_[odd, np.eye(16, dtype=int)[:, ::5]]
    assert rank25(odd) == 10 and rank25(full) == 12
    a, d = mm(np.vstack([ev(3, 1), ev(3, 4)]), k.T)
    assert np.any(a)
    n = 2 if np.any(d) else 1
    if n == 1:
        assert z @ ev(6, 4) % 5
    cols = [a, d] if n == 2 else [a, k[:, 0]]
    y = np.array(cols+[[0, 0, 1]]).T
    gram = mm(pw(y.T, 5), y)
    co = mm(inv(y), k)
    assert not np.any(co[2])
    grid = np.ones((16, 16), int)
    for i in range(1, 16):
        grid[:, i] = prod[grid[:, i-1], np.arange(16)]
    proj = mm(ker(full.T), inv(grid))
    assert not np.any(mm(mm(proj, grid), full))
    # Last dual row and four unused motion slots in the shared input format.
    packed = np.hstack([n, z, b, gram.ravel(), co.ravel(), proj.ravel(), np.zeros(48, int)])
    tangent = ker(np.vstack([j, np.eye(24, dtype=int)[19+np.flatnonzero(b)[0]]]))
    assert len(tangent) == 4 if n == 1 else 4 <= len(tangent) <= 6
    return k, tangent, odd, inv(y), packed


class Jet:
    """Polynomial with first variation, over F_25."""

    def __init__(self, a, b=0):
        self.a = np.atleast_1d(a)
        self.b = np.broadcast_to(b, self.a.shape)

    def __mul__(self, w):
        if not isinstance(w, Jet):
            w = Jet(w)
        return Jet(mul(self.a, w.a), plus(mul(self.a, w.b), mul(self.b, w.a)))

    __rmul__ = __mul__

    def __add__(self, w):
        return Jet(plus(self.a, w.a), plus(self.b, w.b))

    def __pow__(self, n):
        return self if n == 1 else self*(self**(n-1))


class Section:
    """Even plus odd times the cover generator."""

    def __init__(self, a, b, z):
        self.a, self.b, self.z = a, b, z

    def __mul__(self, w):
        return Section(self.a*w.a+self.b*w.b*self.z, self.a*w.b+self.b*w.a, self.z)

    def __pow__(self, n):
        return self if n == 1 else self*(self**(n-1))


def fifth(k):
    # The projection kills all four pure indices, including the mixed
    # terms of the fifth power at those indices.
    f = up(k.a)**5
    f.a[::5] = 0
    f.b[::5] = 0
    grad = mul(*([k.a]*4), k.b)
    grad[::5] = 0
    return Jet(f.code(5), grad)


def cut(x, i):
    return Jet(np.pad(x.a[i:], (0, i)), np.pad(x.b[i:], (0, i)))


def column(y):
    assert not np.any(y.a[16:]) and not np.any(y.b[16:])
    return np.stack([y.a[:16], y.b[:16]])


def at_marks(even, odd):
    return np.array([plus(*times(f, ev(len(f)-1, t))) for t in (1, 4) for f in (even, odd)])


def differentiate(z, b, p, c, dz, db, dp, dc):
    Z, B = Jet(z, dz), Jet(b, db)
    R = Jet(ST)*B
    X = [Section(Jet(a, i), Jet(y, j), Z) for a, y, i, j in zip(p, c, dp, dc)]
    v, t, x, y = X
    phi = Jet([0]*16)
    for w in X:
        phi = phi+2*w.b*fifth(w.a)+3*(w.b**3)*(w.a**3)*Z
    errors = [phi+(v*(t**3)*x*y).b, R*(v*(y**3)).b, R*((t**3)*y).b, (R**2)*(x*y).b]
    basis = [Jet(m) for m in np.eye(16, dtype=int)[::5]]
    for r in np.eye(4, dtype=int):
        basis.append(Z**2*Jet(r))
    for r in np.eye(2, dtype=int):
        basis.append(Jet(D)*B**2*Jet(r))
    for j in (1, 2):
        a = 4*Jet(D)*B**2*cut(B, j)
        for w in X:
            a = a+(w.a**5)*cut(w.a, j)+(w.b**6)*(Z**2)*cut(Z, j)
        basis.append(a)
    t3, vxy = t**3, v*x*y
    e, o = t3.a+vxy.a, t3.b+vxy.b
    assert not np.any(at_marks(e.a, o.a))
    return np.stack([column(q) for q in basis+errors], axis=-1), at_marks(e.b, o.b)


def support(v):
    return ''.join(a for a, b in zip('vTxy', v) if b)


def cubic_test(z, b, p, c, k, beta, projection, joint, case):
    # T=0. An even leading T must be d*l. Test the four coefficients of l^3.
    d3 = mul(*([np.array([1, 0, 4])]*3))
    r = mul(ST, b)
    l = plus(times(beta, c[3], r), times(c[2], mul(p[0], p[3])), times(c[3], mul(p[0], p[2])))
    tests = mm(np.stack([mul(d3, a, l) for a in np.eye(4, dtype=int)]), projection.T)
    packed = np.c_[np.zeros((4, 4), int), tests]
    relation = ker(joint)
    cubics = mm(np.diag([1, 3, 3, 1]), mm(packed, relation.T)).T
    assert rank25(cubics) == (4 if case == 0 else 2)
    multiples = np.vstack([np.pad(cubics, ((0, 0), (i, 2-i))) for i in range(3)])
    assert rank25(multiples) == 6
    if case == 0:
        return
    # For a nonzero odd leading T, normalize its coefficient to one.
    evs = np.stack([ev(3, t) for t in (1, 4)])
    vals = mm(k[:2], evs.T)
    zm = np.array([z @ ev(6, t) % 5 for t in (1, 4)])
    roots = []
    for w in zm:
        r0 = np.arange(25)
        hits = np.flatnonzero(plus(pw(r0, 3), times(3, w, r0)) == 0)
        assert len(hits) == 3
        roots.append(hits)
    ns = mm(mm(np.array(list(product(*roots))), inv(vals)), k[:2])
    assert len(ns) == 9
    for n in ns:
        e = plus(mul(n, n, n), times(3, mul(z, n)))
        o = plus(times(3, mul(n, n)), z)
        w = plus(times(c[2], mul(p[0], p[3], e)), times(beta, mul(r, p[3], o)))
        condition = np.r_[at_marks(e, o), mm(projection, w[:, None]).ravel()]
        assert rank25(np.vstack([joint, condition])) == 3


def verify(row, matrices, data, case):
    z, b, _ = row
    k, tangent, odd, y_inv, _ = matrices
    stats = Counter()
    for w in np.unique(data[:, 3:15], axis=0):
        rows = data[np.all(data[:, 3:15] == w, axis=1)]
        m = rows[0, 3:].reshape(4, 4).T
        a = mm(m[:, 1:], y_inv)
        c, normal = m[:, 0], m[:, 3]
        p = mm(a, k)
        frame = np.c_[a, c]
        assert np.array_equal(mm(pw(frame.T, 5), frame), np.diag([1, 1, 1, 3]))
        # The last tangent is the odd change in the transverse row.
        motions = np.vstack([np.c_[tangent, np.zeros(len(tangent), int)], np.eye(25, dtype=int)[-1]])
        marks, ds = [], []
        for v in motions:
            dp = mm(a, v[:12].reshape(3, 4))
            dc = times(v[-1], normal)
            (f, df), dmark = differentiate(z, b, p, c, v[12:19], v[19:24], dp, dc)
            marks.append(dmark)
            ds.append(df)
        basis, errors = f[:, :12], f[:, 12:]
        assert rank25(np.c_[basis, odd]) == rank25(basis) == 12
        ix = red(basis.T)[1]
        inverse_block = inv(basis[ix])
        projection = ker(basis.T)
        for _, alpha, beta in rows[:, :3]:
            coeff = np.array([1, alpha, beta, times(pw(beta, 3), inverse[alpha])])
            rhs = mm(errors, coeff[:, None])
            assert not np.any(mm(projection, rhs))
            sol = mm(inverse_block, neg[rhs[ix]])
            mixed = np.r_[sol.ravel(), coeff]
            change = mm(np.array(ds).reshape(-1, 16), mixed[:, None]).reshape(len(marks), 16)
            projected = mm(change, projection.T)
            joint = np.c_[marks, projected]
            flag = (support(c), support(normal))
            stats[flag] += 1
            if flag[1] == 'y':
                assert len(joint) == rank25(joint) == 5
            elif flag[1] == 'vT':
                assert np.array_equal(c, [0, 0, 2, 2]) and np.array_equal(p[2], neg[p[3]])
                # Odd change along the missing direction is detected at a mark.
                assert np.any(marks[-1][1::2])
                assert rank25(np.c_[odd, rhs]) == 11
            else:
                assert flag[1] == 'T' and not np.any(p[1]) and not c[1]
                if case == 0:
                    assert np.array_equal(c, [0, 0, 2, 2]) and np.array_equal(p[2], neg[p[3]])
                else:
                    assert flag[0] == 'x' and not np.any(p[2])
                # The joint linear map is injective away from the five T slots.
                assert rank25(joint) == rank25(projected) == len(motions)-5
                assert not np.any(mm(ker(joint.T), np.delete(motions, [8, 9, 10, 11, 24], axis=1)))
                cubic_test(z, b, p, c, k, beta, projection, joint, case)
    return stats


def main():
    record()
    data = list(pairs(2))
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'frames')
        src = Path(__file__).with_name('cyclic_quartic_full.cpp')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', str(src), '-o', exe], check=True)
        for i in (0, 2):
            z, b, _ = data[i]
            other_z, other_b, _ = data[i+1]
            for start, end in [(z, other_z), (b, other_b)]:
                assert np.array_equal(start*(-1)**np.arange(len(start)) % 5, end)
            matrices = prepare(*data[i])
            assert len(matrices[1]) == (4 if i == 0 else 6)
            arg = ' '.join(map(str, matrices[-1]))
            proc = subprocess.run([exe, '--rank-three'], input=arg, text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
            values = np.fromstring(proc.stderr, sep=' ', dtype=int)
            assert values[0] == 406 and not np.any(np.delete(values, [0, 1, 6]))
            assert (values[1], values[6]) == ((10752, 504) if i == 0 else (882, 144))
            rows = np.fromstring(proc.stdout, sep=' ', dtype=int).reshape(-1, 19)
            assert len(rows) == len(np.unique(rows[:, :15], axis=0)) == values[6]
            stats = verify(data[i], matrices, rows, i)
            if i == 0:
                assert stats == {('v', 'y'): 36, ('vx', 'y'): 216, ('x', 'y'): 36, ('xy', 'T'): 216}
            else:
                assert stats == {('xy', 'vT'): 36, ('x', 'T'): 108}
            print(''.join(map(str, z)), ''.join(map(str, b)), values[1], 'frames, hits', dict(stats))
    print('All 648 phase hits checked. No nonconstant special-fiber arc passes the necessary tests.')


if __name__ == '__main__':
    main()
