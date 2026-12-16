"""Three exchanges in the genus-two pair chart, including the odd Picard motions.

See cyclic-quartic-exchanges.md. The integer a + 5*b represents a + b*lambda
over F_5 with lambda^2 = 3. Binary forms have ascending t-degree on s = 1.
"""
from collections import Counter, defaultdict

import numpy as np
import sympy as sp

from cyclic_quartic_double import A, D, ST, rank, record
from cyclic_quartic_double_unitary import jac, mm, neg, prod, red, times as mul, twist_three
from cyclic_quartic_radical import dot, inverse, plus, pw, times


def check_errors():
    v, t, b, z, r, nu, xi, eta = sp.symbols('V T b z R nu xi eta')
    i, j, w = xi*(b+z)/2, eta*(b-z)/2, nu*v
    first = v*(3*b**2+z**2)
    second, third = 4*t**3, r*v
    fourth, fifth = v**3, b*(b**2-z**2)
    # Write the mixed terms with independent coefficients and take their odd parts.
    c, p, q = sp.symbols('c p q')
    for (a, x, y), expected in [
        ((w, i, j), -eta*(c*nu*eta**2*first+p*second)/8),
        ((i, j, w), nu*(c*xi*nu**2*fourth-q*eta*third)/2),
        ((i, w, j), -eta*(c*xi*eta**2*fifth+p*second+4*q*nu*third)/8)
    ]:
        mix = a*t**3*x*y+r*(c*a*y**3+p*t**3*y+q*r*x*y)
        assert sp.expand((mix-mix.subs(z, -z))/2-z*r*expected) == 0


def vectors(n, p=5):
    return np.indices([p]*n, dtype=np.int64).reshape(n, -1).T


def convolve(a, b):
    """Batch products over the prime field."""
    out = np.zeros((len(a), a.shape[1]+b.shape[1]-1), dtype=np.int64)
    for i in range(b.shape[1]):
        out[:, i:i+a.shape[1]] += a*b[:, i:i+1]
    return out % 5


def cube(a):
    return convolve(a, convolve(a, a))


def squarefree(z):
    # Degree five on s = 1 allows one simple root at infinity.
    if not np.any(z[5:]):
        return False
    a, b = z.copy(), np.arange(1, 7)*z[1:] % 5
    while np.any(b):
        n = np.flatnonzero(b)[-1]
        for i in range(len(a)-1, n-1, -1):
            a[i-n:i+1] = (a[i-n:i+1]-a[i]*pow(int(b[n]), -1, 5)*b[:n+1]) % 5
        a, b = b, a
    return np.flatnonzero(a)[-1] == 0


IDX = np.add.outer(np.arange(4)*5, np.arange(4))


def key(phi):
    """Three holes and six antisymmetric differences, packed with no collisions."""
    a = phi[:, IDX]
    i, j = np.triu_indices(4, 1)
    return np.hstack([phi[:, [4, 9, 14]], (a[:, i, j]-a[:, j, i]) % 5]) @ 5**np.arange(9)


def pairs(gram_rank=3):
    """Count all Gram ranks, returning the specified stratum."""
    assert gram_rank in (2, 3)
    y = vectors(5)[1:]
    y = y[y[np.arange(len(y)), np.argmax(y != 0, axis=1)] == 1]
    assert len(y) == 781
    rhs = convolve(cube(y), D[None, :])
    buckets = defaultdict(list)
    for idx, k in enumerate(key(rhs)):
        buckets[k].append(idx)
    z = vectors(7)[1:]
    lhs = 3*cube(z) % 5
    count = Counter()
    for i, k in enumerate(key(lhs)):
        for j in buckets.get(k, []):
            count['matches'] += 1
            if not squarefree(z[i]):
                continue
            count['smooth'] += 1
            diff = (rhs[j]-lhs[i]) % 5
            g = diff[IDX]
            assert not np.any(diff[[4, 9, 14]]) and np.array_equal(g, g.T)
            r = rank(g)
            count[r] += 1
            if r == gram_rank:
                yield z[i], y[j], g
    assert count == {'matches': 206, 'smooth': 90, 2: 4, 3: 30, 4: 56}
    print('206 coefficient matches, 90 squarefree. Gram ranks 2, 3, 4 have counts 4, 30, 56.')


UNITS = np.where(pw(np.arange(25), 6) == 1)[0]
THIRDS = UNITS[pw(UNITS, 3) == 1]


def unitary():
    """Orthogonal triples of row directions with norms 1, 1, 1/3."""
    vs = vectors(3, 25)
    vs = vs[dot(vs, vs) == 1]
    pre = vs[np.arange(len(vs)), np.argmax(vs != 0, axis=1)]
    vs = vs[pre == np.min(times(pre[:, None], UNITS), axis=1)]
    assert len(vs) == 525
    i, j = np.where(dot(vs[:, None, :], vs[None, :, :]) == 0)
    v, t = vs[i], vs[j]
    cross = plus(times(np.roll(v, 1, axis=1), np.roll(t, 2, axis=1)),
                 neg[times(np.roll(t, 1, axis=1), np.roll(v, 2, axis=1))])
    b = times(5, pw(cross, 5))
    assert np.all(dot(b, b) == 2) and np.all(dot(v, b) == 0) and np.all(dot(t, b) == 0)
    assert len(b) == 10500
    return np.stack([v, t, b], axis=1)


def factor(g):
    """Split off successive rank-one forms over F_5 and scale over F_25."""
    expected = rank(g)
    out = []
    while np.any(g):
        v = next(x for x in vectors(4) if (x @ g @ x) % 5)
        x = v @ g % 5
        r = pow(int(x @ v), -1, 5)
        a = np.where(pw(np.arange(25), 6) == r)[0][0]
        out.append(prod[a, x])
        g = (g-r*np.outer(x, x)) % 5
    assert len(out) == expected
    return np.array(out)


def directions(z, big, g, frames):
    base = factor(g)
    assert np.array_equal(mm(pw(base.T, 5), base), g)
    rows = mm(frames.reshape(-1, 3), base).reshape(-1, 3, 4)
    values = mm(rows.reshape(-1, 4), np.array([[1, 1, 1, 1], [1, 4, 1, 4]]).T)
    v, t, b = values.reshape(-1, 3, 2).transpose(1, 0, 2)
    zm = np.array([sum(z) % 5, z @ np.array([1, 4, 1, 4, 1, 4, 1]) % 5])
    for y in THIRDS:
        left = times(v, plus(pw(times(b, y), 2), neg[zm]))
        for w in UNITS:
            for i in np.where(np.all(times(w, left) == pw(t, 3), axis=1))[0]:
                p = times(np.array([w, 1, y])[:, None], rows[i])
                assert np.array_equal(mm(pw(p.T, 5), times(np.array([1, 1, 3])[:, None], p)), g)
                vi, ti, bi = p
                ell = plus(mul(ti, ti, ti), neg[mul(vi, plus(mul(bi, bi), neg[z]))])
                for j in range(2, len(ell)):
                    ell[j] = plus(ell[j], ell[j-2])
                assert not np.any(ell[-2:])
                yield np.hstack([vi, ti, bi, z, big, ell[:8]])


def products(*fs):
    a = fs[0]
    for b in fs[1:]:
        c = np.zeros((len(a), a.shape[1]+b.shape[1]-1), int)
        for i in range(b.shape[1]):
            c[:, i:i+a.shape[1]] = plus(c[:, i:i+a.shape[1]], times(a, b[:, i:i+1]))
        a = c
    return a


def errors(data):
    v, t, b, z, big, _ = np.split(data, [4, 8, 12, 19, 24], axis=1)
    r = products(big, ST[None, :])
    w = products(b, b)
    cols = (products(v, plus(times(3, w), z)), times(4, products(t, t, t)),
            products(r, v), products(v, v, v), products(b, plus(w, neg[z])))
    return np.stack([products(r, f) for f in cols], axis=1)


def dual(row, marked):
    seed = np.split(row, [4, 8, 12, 19, 24])
    v, t, b, z, big, h = seed
    lrow = [neg[plus(mul(b, b), neg[z])], prod[3, mul(t, t)], prod[3, mul(v, b)],
            v, np.zeros(6, int), neg[A % 5]]
    mrow = [mul(*[v]*5), mul(*[t]*5), prod[3, mul(*[b]*5)], prod[4, mul(z, z)],
            prod[2, mul(D, big, big)], np.zeros(12, int)]
    j = jac([lrow, mrow], 0)
    x = twist_three(j, seed) if marked else twist_three(j[10:, :24], seed[:5])
    n, k = x.shape
    assert (n, k) == ((23, 16) if marked else (16, 11))
    r, p = red(np.c_[x, np.eye(n, dtype=int)])
    assert p[:k] == list(range(k))
    u = r[k:, k:]
    assert not np.any(mm(u, x))
    return u[:, -16:]


def independent(block):
    """Batched Gaussian elimination over F_25 on two or three row vectors."""
    a = block.copy()
    rows = np.arange(len(a))
    ok = np.ones(len(a), dtype=bool)
    for j in range(a.shape[1]):
        i = np.argmax(a[:, j, :] != 0, axis=1)
        q = a[rows, j, i]
        ok &= q != 0
        r = times(a[:, j], inverse[q, None])
        for k in range(j+1, a.shape[1]):
            a[:, k] = plus(a[:, k], neg[times(a[rows, k, i][:, None], r)])
    return ok


# Column order as in the note, with indices here starting at zero.
SLOTS = {'xy': [0, 1], 'vx': [2, 3], 'vy': [1, 2, 4]}


def phases(label):
    """Distinct projective coefficients for the exact mixed terms."""
    if label == 'xy':
        return np.array([[i, 1] for i in UNITS])
    if label == 'vx':
        return np.array([[4, i] for i in UNITS])
    return np.array([[1, j, i] for i in UNITS for j in UNITS])


def main():
    record()
    check_errors()
    frames = unitary()
    counts, low, residual, exact = Counter(), Counter(), Counter(), Counter()
    for z, big, g in pairs():
        rows = np.array(list(directions(z, big, g, frames)))
        assert len(rows) and len(np.unique(rows, axis=0)) == len(rows)
        counts['rows'] += len(rows)
        err = errors(rows)
        # The unmarked image is invariant under changing the orthogonal frame.
        u = dual(rows[0], False)
        project = mm(err.reshape(-1, 16), u.T).reshape(len(rows), 5, -1)
        for label, cols in SLOTS.items():
            coeffs = phases(label)
            for i in np.where(~independent(project[:, cols]))[0]:
                low[label] += 1
                exact[label] += int(np.sum(~np.any(mm(coeffs, project[i, cols]), axis=1)))
                test = mm(err[i, cols], dual(rows[i], True).T)
                assert np.all(np.any(mm(coeffs, test), axis=1))
                r = len(red(test)[1])
                if r < len(cols):
                    # The support of the entire space of linear dependencies.
                    free = tuple(c+1 for j, c in enumerate(cols)
                                 if len(red(np.delete(test, j, axis=0))[1]) == r)
                    residual[label, r, free] += 1
    assert counts['rows'] == 22148
    assert low == dict(xy=28, vx=140, vy=380)
    assert exact == dict(xy=4, vx=0, vy=4)
    assert residual == {('vx', 1, (3,)): 34, ('vy', 2, (3,)): 34, ('vy', 2, (3, 5)): 50}
    print('22,148 normalized presentations. Unmarked rank losses:', dict(low))
    print('Exact coefficient choices passing before the marks, then none:', dict(exact))
    print('Marked rank losses by exchange, rank and column support:', dict(residual))
    print('No dependency uses all the columns for its exchange.')


if __name__ == '__main__':
    main()
