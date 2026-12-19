"""Holomorphic period span for the pencil T = c v, at lambda = c^3 = 0.

Exact finite calculations supporting cyclic-prym-spatial-pencil.md.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

VARIABLES = "uvxyw"
WEIGHTS = np.array([2, 0, 3, 3, 1])


def mon(word):
    return np.array([word.count(c) for c in VARIABLES])


def equations(choice):
    """High rows enforce reduction. Low rows specify initial data or differentiation."""
    exponents = np.array(
        [
            m
            for d in range(1, 26, 6)
            for word in combinations_with_replacement(VARIABLES, d)
            if (m := mon(word)) @ WEIGHTS % 6 == 3
        ]
    )
    index = {tuple(x): i for i, x in enumerate(exponents)}
    low = np.where(exponents.max(axis=1) <= 4)[0]
    assert (len(index), len(low)) == (6006, 96)
    assert [index[tuple(mon(c))] for c in "xy"] == [0, 1]
    assert [sum(exponents[low].sum(axis=1) == d) for d in (1, 7, 13, 19)] == [2, 46, 46, 2]

    mixed = [mon(s) for s in ("uuuvxy", "uuxyww", "uvyyyw")]
    linear = [mon(s) for s in ("uuuvvv", "vvvuwy", "vvvvxy")]
    quadratic = mon("vvvvvv")
    A, B, C, D, E = [[{} for _ in exponents] for _ in range(5)]
    for i, m in enumerate(exponents):
        j = (int(sum(m)) + 5) // 6
        high = np.where(m >= 5)[0]
        if not len(high):
            A[i][i] = 1
            D[i] = {index[tuple(m + q)]: -5 * j for q in linear}
            E[i] = {index[tuple(m + quadratic)]: -14 * j}
            continue
        k = high[choice]
        y = m.copy()
        y[k] -= 6
        A[i][i] = 42 * (j - 1)
        if y[k] >= 0:
            A[i][index[tuple(y)]] = -7 * (int(m[k]) - 5)
        for matrix, terms, scale in ((A, mixed, 5), (B, linear, 5), (C, [quadratic], 7)):
            for q in terms:
                if q[k]:
                    column = index[tuple(y + q)]
                    assert column not in matrix[i]
                    matrix[i][column] = int(q[k]) * scale * (j - 1)
    return exponents, low, A, B, C, D, E


def eliminate(rows, p):
    """Return inverse pivots and the two triangular substitution lists."""
    upper, lower, inverse = [], [], []
    for i, row in enumerate(rows):
        r = {k: v % p for k, v in row.items() if v % p}
        steps = []
        while r and min(r) < i:
            k = min(r)
            c = r.pop(k)
            steps.append((k, -c))
            for j, b in upper[k]:
                t = (c * b + r.get(j, 0)) % p
                if t:
                    r[j] = t
                else:
                    r.pop(j, None)
        assert i in r
        d = pow(r.pop(i), -1, p)
        inverse.append(d)
        upper.append([(j, (-d * b) % p) for j, b in r.items()])
        lower.append(steps)
    return np.array(inverse, dtype=np.int64), lower, upper


def grouped(order, lists, scales):
    """Batch independent rows within a triangular substitution."""
    layers = [0] * len(order)
    for i in order:
        layers[i] = max((layers[k] + 1 for k, _ in lists[i]), default=0)
    out = []
    for h in range(max(layers) + 1):
        rows = [i for i, l in enumerate(layers) if l == h]
        offsets, columns, values = [0], [], []
        for i in rows:
            for k, c in lists[i]:
                columns.append(k)
                values.append(c)
            offsets.append(len(columns))
        block = csr_matrix(
            (values, columns, offsets), shape=(len(rows), len(order)), dtype=np.int64
        )
        out.append((np.array(rows), scales[rows, None], block))
    return out


def sparse(rows):
    x, y, z = zip(*((i, j, v) for i, row in enumerate(rows) for j, v in row.items()))
    return csr_matrix((z, (x, y)), shape=(len(rows), len(rows)), dtype=np.int64)


def periods(p, choice):
    X, low, A, B, C, D, E = equations(choice)
    n = len(A)
    # Reorder for sparsity. Even a dense row fits the signed 64-bit bound.
    assert p > 1000 and (n + 1) * p**3 < 2**63
    perm = sorted(range(n), key=lambda i: (-sum(X[i]), len(A[i])))
    loc = {u: i for i, u in enumerate(perm)}
    inverse, lower, upper = eliminate([{loc[k]: v for k, v in A[h].items()} for h in perm], p)
    steps = grouped(range(n), lower, inverse)
    steps += grouped(range(n - 1, -1, -1), upper, np.ones(n, dtype=np.int64))
    A, B, C, D, E = map(sparse, (A, B, C, D, E))
    prev = before = np.zeros((n, len(low)), dtype=np.int64)
    out = []
    for i in range(48):
        if i == 0:
            rhs = np.zeros_like(prev)
            rhs[low] = np.eye(len(low), dtype=np.int64)
        else:
            rhs = (D @ prev + E @ before) * pow(7 * i, -1, p) - B @ prev - C @ before
        Z = rhs[perm] % p
        for rows, scale, block in steps:
            Z[rows] = (Z[rows] + block @ Z) * scale % p
        H = np.zeros_like(Z)
        H[perm] = Z
        assert not ((A @ H - rhs) % p).any()
        before, prev = prev, H
        out.extend(H[:2].copy())
    return np.array(out)


if __name__ == "__main__":
    for p, expected in ((1013, 939), (10007, 1023), (65537, 10822)):
        rows = periods(p, 0)
        assert np.array_equal(rows, periods(p, -1))
        det = int(nmod_mat(rows.tolist(), p).det())
        assert det == expected
        print(p, "two reductions agree, determinant", det)
