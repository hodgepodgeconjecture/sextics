"""Two genuine surfaces of maps and their reflection loci in 180 coefficients.

The equation of the sliced map germ has one residual. Its coefficients give
60 independent linear conditions on the ambient parameters at both seeds.
All arithmetic for the rank witnesses is over F_5.
"""
from collections import defaultdict
from functools import lru_cache

import numpy as np

from cyclic_degree_eighteen import SEEDS, SPLIT, check_map, fermat_jets, linear_data
from cyclic_genus_four import rank
from cyclic_genus_four_node import factors, multiply
from small_denominator_bound import echelon, monomials, polynomial, source

CHANGE = np.array([[0, 1, 1, 3], [1, 0, 0, 0], [0, 1, 2, 4], [0, 3, 4, 1]], dtype=np.int64)
AMBIENT = [m for m in monomials(6) if (m[0]-m[5]) % 3 == 0]


def swap(m):
    return (*m[:3], m[4], m[3], m[5])


def involution(x, k):
    # Evaluate at (b, k*a), dividing by k^(degree/2).
    def reverse(v):
        return np.array([c*pow(k, len(v)//2-i, 5) for i, c in enumerate(v[::-1])]) % 5
    v, p, x1, y, ell, u, d = [reverse(z) for z in np.split(x, SPLIT)]
    if k == 1:
        x1, y = y, x1
    else:
        u = -u
    return np.concatenate([v, p, x1, y, ell, u, d]) % 5


def seed(k):
    f = SEEDS[k-1]
    if k == 1:
        assert np.array_equal(CHANGE.T @ CHANGE % 5, np.eye(4, dtype=np.int64))
        f = tuple(map(tuple, (CHANGE @ np.stack(f[:4]) % 5).tolist())) + f[4:]
    x = np.concatenate(f)
    assert np.array_equal(x, involution(x, k))
    check_map(f)
    data = linear_data(f)
    jac, _, _, _, left = data
    twisted = np.delete(jac[:-1], [i-1 for i in SPLIT+[43]], axis=1)
    assert rank(twisted) == 34 and left @ multiply(factors(f, source)[1], 5) % 5 == 1

    fixed = np.column_stack([(z+involution(z, k)) % 5 for z in np.eye(43, dtype=np.int64)])
    assert rank(fixed) == 24 and rank(jac @ fixed) == 19
    # Recover the quotient by the base involution from invariant functions.
    v, p, x1, y, ell, u, d = map(np.asarray, f)
    if k == 1:
        assert np.any((x1-y) % 5)
        rows = [v, p, (x1+y) % 5]
        uw = multiply([d, ell, u], 5)
        products = [multiply([a, b, c], 5) for a in rows for b in rows for c in rows]
        products += [multiply([uw, a], 5) for a in rows]
        products += [multiply([d, ell, ell, ell], 5), multiply([d, d, u, u, u], 5)]
        assert rank(np.stack(products)) == 10
    else:
        assert rank(np.stack(f[:4])) == 4
    print('Seed', k, 'has 24 fixed variables, rank 19, source value one.')
    return f, data


def projection(k, order):
    f, data = seed(k)
    jac, _, piv, inverse, q = data
    jets = fermat_jets(f, data, order)

    def product(x, y):
        out = defaultdict(int)
        for (i, j), v in x.items():
            for (a, b), w in y.items():
                if i+j+a+b <= order:
                    out[i+a, j+b] += np.convolve(v, w)
        return {t: v % 5 for t, v in out.items() if np.any(v % 5)}

    @lru_cache(None)
    def expand(key):
        if len(key) == 1:
            return {t: np.asarray(z[key[0]]) for t, z in jets.items() if np.any(z[key[0]])}
        cut = len(key)//2
        return product(expand(key[:cut]), expand(key[cut:]))

    def slots(m):
        powers, _ = factors(f, m)
        return tuple(i for i, d in enumerate(powers) for _ in range(d))

    deriv = defaultdict(lambda: np.zeros((37, 43), dtype=np.int64))
    for i in range(6):
        key = slots(tuple(6*int(i == j) for j in range(6)))
        for h in set(key):
            start = sum(map(len, f[:h]))
            j = key.index(h)
            for a, v in expand(key[:j]+key[j+1:]).items():
                for l in range(len(f[h])):
                    deriv[a][l:l+len(v), start+l] += key.count(h)*v
    assert not np.any((deriv[0, 0]-jac) % 5)

    # Extend the constant left kernel to ell(s,t) J(s,t)=0 on the surface.
    left = {(0, 0): q}
    for t in jets:
        if t == (0, 0):
            continue
        err = np.zeros(43, dtype=np.int64)
        for a, v in left.items():
            if a[0] <= t[0] and a[1] <= t[1]:
                err += v @ deriv[t[0]-a[0], t[1]-a[1]]
        left[t] = -err[piv] @ inverse % 5
        assert not np.any((left[t] @ jac+err) % 5)

    def column(m):
        out = defaultdict(int)
        for (i, j), v in left.items():
            for (a, b), w in expand(slots(m)).items():
                if i+j+a+b <= order:
                    out[i+a, j+b] += v @ w
        return np.array([out[t] for t in jets]) % 5

    rows = np.column_stack([column(m) for m in AMBIENT])
    cols = {m: v for m, v in zip(AMBIENT, rows.T)}
    if k == 1:
        assert all(not np.any((v+cols[swap(m)]) % 5) for m, v in cols.items())
        anti = [m for m in AMBIENT if m > swap(m)]
    else:
        assert all(not np.any(v) for m, v in cols.items() if m[0] % 2 == 0)
        anti = [m for m in AMBIENT if m[0] % 2]
    assert len(anti) == (66 if k == 1 else 60)
    # The directions removed by linear coordinate changes are outside the box.
    box = np.column_stack([cols[m] for m in anti if max(m) <= 4])
    assert box.shape[1] == 60 and rank(box) == rank(rows) == 60
    assert not any(np.any(v) for m, v in cols.items() if max(m) >= 5)
    ranks = [rank(box[:(n+1)*(n+2)//2]) for n in range(order+1)]
    print('Cumulative ranks on the 60 columns:', ranks)
    return ranks


def check_equations():
    assert len(AMBIENT) == 180 and set(polynomial) <= set(AMBIENT)
    assert {m: c for m, c in polynomial.items() if c % 5} == {
        tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    assert source == (3, 0, 0, 3, 0, 0)
    extra = {swap(m): c for m, c in polynomial.items() if swap(m) not in polynomial}
    assert extra == {(1, 1, 0, 3, 0, 1): 5, (1, 0, 3, 1, 0, 1): 5}
    enlarged = polynomial | extra
    assert all(enlarged[swap(m)] == c for m, c in enlarged.items())
    assert {m for m in polynomial if m[0] % 2 == 0 and max(m) < 6} == {
        (2, 0, 0, 1, 1, 2), (0, 1, 3, 1, 1, 0)}


if __name__ == '__main__':
    check_equations()
    assert projection(1, 10) == [1, 3, 6, 10, 15, 21, 28, 36, 44, 54, 60]
    assert projection(2, 14) == [1, 3, 6, 10, 15, 20, 24, 30, 38, 48, 54, 55, 56, 58, 60]
