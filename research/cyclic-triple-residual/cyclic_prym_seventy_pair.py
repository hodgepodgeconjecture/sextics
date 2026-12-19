"""Two opposite tangents on a family of dimension 72.

Python 3.10+, NumPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from functools import cache
from itertools import combinations_with_replacement

import numpy as np
from cyclic_prym_seventy import M, P, basis, inverse, kernel, rank, seed, weight

L = np.array(
    [7, 12, 7, 4, 4, 6, 16, 15, 9, 1, 5, 12, 0, 0, 0, 0, 12, 1, 8, 11, 2, 8, 0, 10, 0, 11, 12, 0]
)
R = np.array([13, 4, 12, 0, 9, 8, 8, 0, 1, 15, 8, 14])
A = np.array(
    [
        0,
        0,
        8,
        11,
        4,
        9,
        9,
        2,
        8,
        15,
        1,
        12,
        10,
        7,
        8,
        5,
        15,
        12,
        16,
        1,
        12,
        12,
        10,
        3,
        11,
        0,
        0,
        0,
        15,
        10,
        3,
        4,
        15,
        10,
        11,
        13,
        0,
        1,
        0,
        0,
        3,
        0,
        0,
        15,
        8,
        0,
        0,
        15,
        1,
        10,
        1,
        11,
        15,
        9,
        1,
        15,
        16,
        10,
        1,
        0,
    ]
)
B = np.array(
    [
        0,
        0,
        0,
        1,
        12,
        14,
        7,
        16,
        0,
        5,
        4,
        2,
        15,
        1,
        8,
        3,
        10,
        7,
        10,
        15,
        13,
        13,
        2,
        14,
        0,
        15,
        13,
        6,
        11,
        4,
        11,
        16,
        3,
        10,
        1,
        1,
        14,
        11,
        0,
        5,
        0,
        0,
        12,
        11,
        6,
        10,
        13,
        16,
        1,
        0,
        16,
        16,
        14,
        9,
        12,
        6,
        14,
        10,
        0,
        0,
    ]
)


@cache
def mon(d):
    return [
        tuple(idx.count(i) for i in range(6))
        for idx in combinations_with_replacement(range(6), d)
    ]


@cache
def slots(g):
    return [
        (i, m)
        for e in range(3)
        for i in range(8)
        for m in mon(3)
        if m[2] % 3 == e and (weight(m) - 3 * (i // 4)) % 6 == g
    ]


def add(u, v):
    return tuple(i + j for i, j in zip(u, v))


def divided(x, h, g):
    """Multiply by x of character h with input of character g, discarding carries."""
    rows = {
        m: i
        for i, m in enumerate(
            m for e in range(3) for m in mon(6) if m[2] % 3 == e and weight(m) == (h + g) % 6
        )
    }
    z = np.zeros((len(rows), len(slots(g))), dtype=np.int64)
    assert len(x) == len(slots(h))
    for a, (i, u) in zip(x, slots(h)):
        for col, (j, v) in enumerate(slots(g)):
            if u[2] % 3 + v[2] % 3 < 3 and M[i, j]:
                z[rows[add(u, v)], col] += a * M[i, j]
    return z % P


def trace(y):
    """Use all cubics as multipliers of the six fixed slots."""
    rows = {m: i for i, m in enumerate(mon(6))}
    c = np.zeros((len(rows), 6 * 56), dtype=np.int64)
    for j, m in enumerate(mon(3)):
        for i, u in enumerate(basis(3)):
            c[rows[add(m, u)], 6 * j : 6 * j + 6] = y[[0, 1, 2, 4, 5, 6], i]
    h = np.zeros(len(rows), dtype=np.int64)
    for a, (i, u) in zip(A, slots(1)):
        for b, (j, v) in zip(B, slots(5)):
            if u[2] % 3 == 0 and v[2] % 3 == 0:
                h[rows[add(u, v)]] += a * b * (M[3, i] * M[7, j] - M[7, i] * M[3, j])
    assert (rank(c), rank(np.column_stack([c, h]))) == (321, 322)


def check_quadric(y):
    # Treat the T and T^2 blocks successively, with the two central tangents fixed.
    first = []
    second = []
    blocks = []
    for a, g in [(A, 1), (B, 5)]:
        d = divided(y, 0, g)
        j = divided(np.r_[a[:40], np.zeros(20, dtype=np.int64)], g, 0)
        e = d[37:59, 40:56]
        f = d[59:, 56:]
        assert rank(e) == 16 and rank(f) == 4
        r = kernel(f.T).T
        first.append(kernel(e.T).T @ j[37:59, 64:92] % P)
        second.append(r @ j[59:, 92:] % P)
        blocks.append((e, j, r, g))
    u = np.vstack(first)
    w = np.vstack(second)
    assert rank(u) == 12 and rank(w) == 11
    z = kernel(u)
    row = kernel(w.T).T
    mat = np.zeros((16, 16), dtype=np.int64)
    for i, (e, j, r, g) in enumerate(blocks):
        # Solve e c = -j L for each of the 16 basis directions.
        t = kernel(np.column_stack([e, j[37:59, 64:92] @ z % P]))
        c = t[:16] @ inverse(t[16:]) % P
        assert not ((e @ c + j[37:59, 64:92] @ z) % P).any()
        for l, col in enumerate(c.T):
            v = np.zeros(60, dtype=np.int64)
            v[40:56] = col
            grad = divided(v, g, 0)
            mat[l] += (row[0, 6 * i : 6 * i + 6] @ r @ grad[59:, 64:92] @ z) % P
    assert rank(mat + mat.T) == 11


def run():
    y = seed().reshape(8, 36)
    trace(y)
    y0 = np.array([y[i, basis(3).index(u)] for i, u in slots(0)[:64]])
    check_quadric(np.r_[y0, np.zeros(40, dtype=np.int64)])
    z = np.r_[y0, L, R]
    d = [divided(z, 0, g) for g in range(6)]
    ranks = [rank(a) for a in d]
    assert ranks == [92, 59, 60, 87, 60, 59]
    for a, g in [(A, 1), (B, 5)]:
        assert not (d[g] @ a % P).any()
    null = np.zeros_like(d[1])
    jac = np.block(
        [[d[1], null, divided(A, 1, 0)[:, 64:]], [null, d[5], divided(B, 5, 0)[:, 64:]]]
    )
    assert rank(jac) == 138
    h = kernel(d[3])
    assert h.shape[1] == 17
    for v, i, w, j in [(A, 1, B, 5), (B, 5, A, 1)]:
        r = 2 * i % 6
        q = divided(v, i, i) @ v % P
        mixed = divided(w, j, 3) @ h % P
        assert rank(np.column_stack([d[r], q, mixed])) == 62
    print("Divided ranks", *ranks)
    print("Trace 321 322, first and second 12 11, quadric 11, joint 138, pure tests 62 62")


if __name__ == "__main__":
    run()
