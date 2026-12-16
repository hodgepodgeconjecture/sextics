"""Genus-two pair reductions over five with B1 nonzero.

Z, B4 and B1 are over F_5. The four projected rows can use arbitrary
algebraic coefficients. Compute the remaining Frobenius Gram matrices,
then impose the marked equations on the four full-rank cases.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import sympy as sp

from cyclic_quartic_double import D, mul, power, rank, solve
from cyclic_quartic_double_unitary import add, prod


def decode(i, n):
    return np.array([i//5**k % 5 for k in range(n+1)])


def gram(row, c):
    i, j, k = row[:3]
    z, l, b = decode(i, 6), decode(j, 1), decode(k, 4)
    r, q = row[4:8], row[8:12]
    assert not np.any((mul(D, l, 3*mul(b, b)+mul(z, l, l))-mul(z, z, q)-power(r, 5)) % 5)
    rem = (mul(D, b, mul(b, b)+3*mul(z, l, l))-c*power(z, 3)) % 5
    assert not np.any(rem[[4, 9, 14]])
    g = np.zeros((5, 5), int)
    g[:4, :4] = rem[np.arange(4)[:, None]*5+np.arange(4)]
    g[:4, 4], g[4, :4], g[4, 4] = r, q, c
    return g


def free_entry(row):
    # Over F_5[c], det G and the entries of G^t adj(G)^[5] must all vanish.
    # A subset of the entries in any order suffices when their gcd is 1.
    c = sp.Symbol('c')
    a = gram(row, 0)
    b = (gram(row, 1)-a) % 5
    g = sp.Matrix(a)+sp.Matrix(b)*c

    def poly(f):
        return sp.Poly(f, c, modulus=5)

    def det(m):
        h = poly(0)
        for perm in permutations(range(m.rows)):
            inv = sum(i > j for k, i in enumerate(perm) for j in perm[k+1:])
            term = poly((-1)**inv)
            for k, j in enumerate(perm):
                term *= poly(m[k, j])
            h += term
        return h

    gcd = det(g)
    for j in range(5):
        col = [det(g.minor_submatrix(j, i))**5 * (-1)**(i+j) for i in range(5)]
        for k in range(5):
            gcd = gcd.gcd(sum(poly(g[i, k])*col[i] for i in range(5)))
            if gcd.degree() == 0:
                return
    raise AssertionError('unresolved c')


def value(f, t):
    return sum(x*t**i for i, x in enumerate(f)) % 5


def full_rank(row, h):
    # Use the last four columns of the unknown frame as basis L.
    g = h[1:, 1:]
    inv = solve(g)[0]
    x = inv@h[1:, :] % 5
    assert np.array_equal(x.T@g@x % 5, h)
    r = inv@g.T % 5
    assert np.array_equal(r@r@r % 5, np.eye(4))
    c = x[:, 4]
    tr = np.stack([c, r@c, r@r@c], axis=1) % 5
    assert rank(tr) == 3
    # At one mark the even vector vanishes. At the other, divided by
    # sqrt(Z), it is c + R c + 3 R^2 c.
    marks = []
    for t in [1, -1]:
        z = value(decode(row[0], 6), t)
        assert z in (1, 4)
        v = x@np.array([1, t, 1, t, 0]) % 5
        if not np.any(v):
            marks.append(0)
        else:
            assert np.array_equal(v, (1 if z == 1 else 2)*tr@np.array([1, 1, 3]) % 5)
            marks.append(1)
    assert sorted(marks) == [0, 1]


def split(row, h):
    z, l, b = [decode(i, n) for i, n in zip(row, (6, 1, 4))]
    assert l[0] == 1
    p = b[:4].copy()
    for i in range(1, 4):
        p[i] = (p[i]-l[1]*p[i-1]) % 5
    assert np.array_equal(mul(l, p), b)
    j = np.r_[p, 1]
    k = next(u for u in h if np.any((u-u[4]*j) % 5))
    v = (k-k[4]*j)[:4] % 5
    t = np.stack([np.r_[v, 0], j])
    right = solve(t)[0]
    g = right.T@h@right % 5
    assert np.array_equal(t.T@g@t % 5, h)
    assert any(not np.any((power(p, 2)-z-c*power(v, 2)) % 5) for c in range(1, 5))
    resultant = np.column_stack([np.pad(f, (i, 2-i)) for f in [v, p] for i in range(3)])
    assert rank(resultant) == 6
    if np.array_equal(h, h.T):
        assert g[0, 1] == g[1, 0] == 0
        assert rank(np.stack([v, p, mul([0, 1, 0], l)])) == 3
    else:
        assert not g[0, 0] and not g[1, 1] and (g[1, 0]+g[0, 1]) % 5 == 0
    return z, l, p, v, g


def dependent(row, h):
    z, l, b = [decode(i, n) for i, n in zip(row, (6, 1, 4))]
    assert any(value(l, t) == value(b, t) == 0 for t in (1, -1))
    marks = set()
    for t in (1, -1):
        u = h@np.array([1, t, 1, t, 0]) % 5
        for q in np.flatnonzero(np.diag(prod) == value(z, t)):
            vec = add[u, prod[h[:, 4], q]]
            if np.any(vec):
                first = vec[np.flatnonzero(vec)[0]]
                marks.add(tuple(prod[vec, np.flatnonzero(prod[first] == 1)[0]]))
            else:
                marks.add(None)
    assert len(marks) == 4
    return None in marks


def field_test():
    # alpha^6 = 2 + 2 alpha^5. The full cycle also proves primitivity.
    x = sp.Symbol('x')
    assert sp.Poly(x**6-2-2*x**5, x, modulus=5).is_irreducible
    n = 5**6-1
    digits = 5**np.arange(6)
    powers = np.zeros((n, 6), dtype=np.int64)
    powers[0, 0] = 1
    for j in range(1, n):
        a = powers[j-1]
        powers[j] = [2*a[5] % 5, a[0], a[1], a[2], a[3], (a[4]+2*a[5]) % 5]
    keys = powers@digits
    assert np.array_equal(np.sort(keys), np.arange(1, n+1))
    log = np.full(n+1, -1)
    log[keys] = np.arange(n)
    m = n//24
    indices = np.arange(m)
    s = powers[indices]
    f = s+powers[25*indices % n]+3*powers[625*indices % n]
    plus, minus = (log[((f+sign*s) % 5)@digits] for sign in [1, -1])
    assert min(plus) >= 0 and min(minus) >= 0
    a, b = (plus-indices) % n, (minus-indices) % n
    # Hash the two ratios and the exponent modulo F_25^*.
    def key(u, v, w):
        return ((u % n)*n+(v % n))*m+(w % m)

    i, j = np.triu_indices(m)
    pairs = key(a[i]+a[j], b[i]+b[j], i+j)
    targets = key(3*a[:, None]-a, 3*b[:, None]-b, 3*indices[:, None]-indices)
    sorted_pairs = np.sort(pairs)
    counts = (np.searchsorted(sorted_pairs, targets, side='right')
              - np.searchsorted(sorted_pairs, targets, side='left'))
    assert np.array_equal(counts, np.eye(m, dtype=int))
    print('The 651 matches over F_(5^6) are all diagonal.')


def candidates():
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'odd')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra',
                        str(Path(__file__).with_suffix('.cpp')), '-o', exe], check=True)
        output = subprocess.check_output([exe], text=True)
    rows = np.fromstring(output, sep=' ', dtype=np.int64).reshape(-1, 12)
    assert len(rows) == 352
    return rows


def main():
    rows = candidates()
    counts = Counter()
    for row in rows:
        if row[3] < 0:
            free_entry(row)
            counts['free'] += 1
            continue
        h = gram(row, row[3])
        r, joint = rank(h), rank(np.vstack([h, h.T]))
        counts[r, joint] += 1
        if (r, joint) == (4, 4):
            full_rank(row, h)
        if (r, joint) == (2, 2):
            split(row, h)
            counts['symmetric'] += int(np.array_equal(h, h.T))
            counts['zero mark'] += int(dependent(row, h))
    assert counts == {'free': 12, (5, 5): 140, (4, 5): 128, (4, 4): 4,
                      (3, 5): 40, (3, 4): 4, (2, 2): 24, 'zero mark': 8, 'symmetric': 12}
    print('12 free entries excluded. Four full-rank and 24 dependent patterns remain.')
    field_test()


if __name__ == '__main__':
    main()
