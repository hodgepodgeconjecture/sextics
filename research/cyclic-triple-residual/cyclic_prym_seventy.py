"""A rank-eight family detecting the entire rotation-fixed (1,3) part.

Python 3.10+, NumPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from functools import cache
from itertools import combinations, combinations_with_replacement

import numpy as np
from flint import nmod_mat

P = 17
K = 5 * pow(7, -1, P) % P
WEIGHTS = (2, 0, 0, 3, 3, 1)
M = np.diag([2, K, K, 2, 2, K, K, 2])[[0, 2, 1, 3, 4, 6, 5, 7]]
ID = np.eye(8, dtype=np.int64)
SELECT = ID[[0, 1, 2, 4, 5, 6]]


def mat(a):
    return nmod_mat(*a.shape, (a % P).ravel().tolist(), P)


def array(a):
    return np.array(a.tolist(), dtype=np.int64)


def rank(a):
    return mat(a).rank()


def pivots(a):
    b, r = mat(a).rref()
    return np.argmax(array(b)[:r] != 0, axis=1)


def kernel(a):
    b, n = mat(a).nullspace()
    return array(b)[:, :n]


def inverse(a):
    return array(mat(a).inv())


def weight(m):
    return sum(x * y for x, y in zip(m, WEIGHTS)) % 6


@cache
def basis(d):
    mon = [
        tuple(idx.count(i) for i in range(6))
        for idx in combinations_with_replacement(range(6), d)
        if idx.count(2) % 3 == 0
    ]
    return sorted(mon, key=weight)


@cache
def products(e):
    pos = {m: i for i, m in enumerate(basis(3 + e))}
    return np.array(
        [[pos[tuple(x + y for x, y in zip(a, b))] for b in basis(e)] for a in basis(3)]
    )


def mult(y, rows=M, e=3):
    """Columns of multiplication by the cubics rows @ y on degree e."""
    b = rows @ y.reshape(8, 36) % P
    indices = products(e)
    out = np.zeros((len(rows), len(basis(e)), len(basis(3 + e))), dtype=np.int64)
    out[:, np.arange(len(basis(e))), indices] = b[:, :, None]
    return out.reshape(-1, out.shape[-1]).T


def seed():
    y = np.zeros((8, 36), dtype=np.int64)
    y[:4, :8] = [
        [1, 0, 0, 0, 0, 4, 0, 4],
        [0, 1, 0, 2, 12, 9, 6, 1],
        [0, 0, 1, 3, 14, 0, 7, 0],
        [0, 0, 0, 15, 2, 15, 1, 6],
    ]
    y[4:, 19:27] = [
        [0, 0, 0, 0, 0, 0, 0, 1],
        [1, 14, 16, 5, 3, 13, 14, 0],
        [0, 14, 15, 3, 5, 1, 12, 0],
        [0, 11, 2, 0, 2, 0, 0, 0],
    ]
    assert rank(y) == 8
    f = np.array([int(6 in m) for m in basis(6)], dtype=np.int64)
    for s in ("303000", "310110", "200112", "110031", "103011", "013110"):
        f[basis(6).index(tuple(map(int, s)))] += K
    y = y.reshape(-1, 1)
    assert not ((mult(y) @ y - 2 * f[:, None]) % P).any()
    return y


def rotations(y):
    out = []
    for i, j in combinations(range(8), 2):
        r = np.zeros_like(ID)
        r[i, j] = 1
        r[j, i] = -1
        out.append((inverse(M) @ r @ y.reshape(8, 36) % P).ravel())
    return np.column_stack(out)


def velocities(y):
    d = mult(y)
    # Check the six weight pieces of the differential.
    ranks = []
    for j in range(6):
        rows = [i for i, m in enumerate(basis(6)) if weight(m) == j]
        cols = [
            36 * l + i
            for l in range(8)
            for i, m in enumerate(basis(3))
            if (weight(m) - 3 * (l // 4)) % 6 == j
        ]
        ranks.append(rank(d[np.ix_(rows, cols)]))
    assert ranks == [49, 37, 39, 45, 38, 37] and rank(d) == 245
    print("Differential", *ranks)
    ell = kernel(d.T).T
    h = kernel(d)
    free = sorted(set(range(288)) - set(pivots(d)))
    h = h @ inverse(h[free]) % P
    z = np.array(
        [
            9,
            10,
            7,
            0,
            14,
            16,
            3,
            7,
            2,
            5,
            8,
            8,
            5,
            5,
            13,
            5,
            16,
            12,
            10,
            13,
            5,
            4,
            14,
            15,
            8,
            6,
            15,
            3,
            5,
            10,
            8,
            7,
            14,
            12,
            3,
            15,
            5,
            11,
            5,
            13,
            8,
            1,
            14,
        ],
        dtype=np.int64,
    )
    a = h @ z[:, None] % P
    l = mult(a)
    t = ell @ l % P
    assert not (d @ a % P).any() and not (t @ a % P).any() and rank(t @ h) == 1
    q = np.vstack([d, t])
    i, j = pivots(q.T), pivots(q)
    right = np.zeros(q.T.shape, dtype=np.int64)
    right[np.ix_(j, i)] = inverse(q[i][:, j])
    # The second coefficient of an actual arc.
    b = -right[:, :246] @ (l @ a % P) * pow(2, -1, P) % P
    assert not ((2 * d @ b + l @ a) % P).any() and not (t @ b % P).any()
    v = kernel(q)
    change = rotations(y)
    cols = pivots(np.column_stack([change, v]))
    assert len(cols) == 42 and rank(change) == 28
    v = v[:, cols[28:] - 28]
    w = -right @ np.vstack([l @ v, ell @ mult(b) @ v]) % P
    assert not (q @ v % P).any() and not ((d @ w + l @ v) % P).any()
    assert not ((t @ w + ell @ mult(b) @ v) % P).any()
    return a, v, w


def minors(v, w):
    """Alternating coefficients in slots 3 and 7, with the first argument in v."""
    a = (M @ v.reshape(8, -1) % P).reshape(8, 36, -1)
    b = (M @ w.reshape(8, -1) % P).reshape(8, 36, -1)
    c = (
        a[3, :, None, :, None] * b[7, None, :, None, :]
        - a[7, :, None, :, None] * b[3, None, :, None, :]
    )
    i, j = np.triu_indices(14, 1)
    out = np.zeros((246, len(i)), dtype=np.int64)
    np.add.at(out, products(3), c[:, :, i, j])
    return out % P


def run():
    y = seed()
    a, v, w = velocities(y)
    c = mult(y, SELECT)
    x = np.column_stack([c, minors(v, v)])
    dx = np.column_stack([mult(a, SELECT), minors(v, w) + minors(w, v)])
    block = np.block([[x, np.zeros_like(x)], [dx, x]])
    e = mult(y, ID, 1)
    de = mult(a, ID, 1)
    r = rank(c), rank(x), rank(block), rank(e), rank(np.column_stack([e, de]))
    print("Six slots, augmented, doubled, degree four, joint", *r)
    assert r == (201, 235, 471, 40, 75)


if __name__ == "__main__":
    run()
