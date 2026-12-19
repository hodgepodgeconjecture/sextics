"""Four motions with a rank-five trace on the protected member.

Python 3.10+, NumPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from functools import cache
from flint import nmod_mat
import numpy as np

p = 5
symbols = "uvTxyw"
weights = dict(zip(symbols, (2, 0, 0, 3, 3, 1)))
slots = [(3, 0), (2, 0), (2, 3), (1, 3), (2, 0), (2, 3), (2, 0), (2, 4), (4, 2), (3, 3), (3, 3)]
seed = [
    "1TTT",
    "3xx 4yy 1vv",
    "1uw 1vx 3vy",
    "1x 2y",
    "1vv 4xx 2xy",
    "3vx 3vy",
    "2xx 4xy 2yy 2vv",
    "1uu 4xw",
    "1uuuu 1uuxw 4vvww 4xxww 1xyww 3yyww",
    "1www 2vvx 3xxx 2xxy 4vvy 3yyy 1uvw",
    "1www 2vvx 1xxx 4xxy 3xyy 1vvy 2yyy 4uvw",
]
fixed = [(1, "vv"), (2, "uw"), (5, "uw"), (7, "uu"), (9, "www"), (8, "uTTT")]
free = [(7, "xw"), (7, "yw"), (1, "xx"), (1, "xy")]
labels = ("uuux", "uuuy", "uvvw", "vvvx", "vvvy")


def mon(a, b=""):
    return "".join(sorted(a + b, key=symbols.index))


def basis(n, w, j):
    return [
        "".join(m)
        for m in combinations_with_replacement(symbols, n)
        if sum(weights[x] for x in m) % 6 == w % 6 and m.count("T") % 3 == j
    ]


def columns(j):
    return [(i, t) for i, (n, w) in enumerate(slots) for t in basis(n, w, j)]


def add(*args):
    a = defaultdict(int)
    for g in args:
        for m, r in g.items():
            a[m] += r
    return {m: r % p for m, r in a.items() if r % p}


def mul(*args):
    a = {"": 1}
    for g in args:
        b = defaultdict(int)
        if isinstance(g, int):
            g = {"": g}
        for m, r in a.items():
            for n, s in g.items():
                b[mon(m, n)] += r * s
        a = add(b)
    return a


def data():
    v = [{mon(row[1:]): int(row[0]) for row in line.split()} for line in seed]
    assert all(set(g) <= set(basis(n, w, 0)) for g, (n, w) in zip(v, slots))
    Y, r, s, d, A, B, C, f, g, h, i = v
    delta = add(mul(A, C), mul(-1, B, B))
    eta = add(mul(A, r, r), mul(2, B, r, s), mul(C, s, s), mul(-1, d, d, delta))
    assert add(mul(Y, Y), eta, mul(f, g), mul(h, i)) == {x * 6: 1 for x in symbols}
    grad = [
        mul(2, Y),
        mul(2, add(mul(A, r), mul(B, s))),
        mul(2, add(mul(B, r), mul(C, s))),
        mul(-2, d, delta),
        add(mul(r, r), mul(-1, d, d, C)),
        mul(2, add(mul(r, s), mul(d, d, B))),
        add(mul(s, s), mul(-1, d, d, A)),
        g,
        f,
        i,
        h,
    ]
    return v, grad


def jacobian(grad, j):
    rows = basis(6, 0, j)
    cols = columns(j)
    J = nmod_mat(len(rows), len(cols), p)
    for k, (i, t) in enumerate(cols):
        for m, r in grad[i].items():
            J[rows.index(mon(m, t)), k] = r
    return J


def motions(grad):
    ranks = [jacobian(grad, j).rank() for j in range(3)]
    assert ranks == [49, 22, 10]
    col = columns(0)
    J = jacobian(grad, 0)
    extra = [[int((i, t) == (k, m)) for i, t in col] for k, m in fixed + free]
    M = nmod_mat(J.tolist() + extra, p)
    assert M.nrows() == M.ncols() == 59 and M.det() == 1
    print("Ranks", ranks, "slice determinant", M.det())
    return np.array(M.inv().tolist(), dtype=np.int64)[:, -4:]


# Evaluate on projective representatives, putting T=0. The first six slots
# after Y do not depend on T. The only T derivative comes from Y itself.
z = "uvxyw"
points = np.array(
    [a for a in product(range(p), repeat=5) if next((x for x in a if x), 0) == 1], dtype=np.int64
)
N = len(points)
assert N == 781


@cache
def value(m):
    v = np.ones(N, dtype=np.int64)
    for x in m:
        v = v * points[:, z.index(x)] % p
    return v


def differential(entries, K):
    X = np.zeros((N, 11), dtype=np.int64)
    D = np.zeros((9, N, 11), dtype=np.int64)
    for j, (i, m) in enumerate(columns(0)):
        if "T" in m:
            assert i in (0, 8)
            if i == 8:
                assert not entries[i].get(m) and not K[j].any()
            continue
        u = value(m)
        n = entries[i].get(m, 0)
        X[:, i] += n * u
        for x in m:
            D[z.index(x), :, i] += n * value(m.replace(x, "", 1))
        D[5:, :, i] += u * K[j, :, None]
    return X % p, D % p


def dg(X, V):
    r, s, d, A, B, C = X[:, 1:7].T
    u, v, t, a, b, c = V[:, 1:7].T
    O = np.zeros(N, dtype=np.int64)
    G = A * u + B * v + a * r + b * s
    H = B * u + C * v + b * r + c * s
    J = a * d + A * t
    K = b * d + B * t
    L = c * d + C * t
    M = -t * (A * C - B * B) - d * (a * C + A * c - 2 * b * B)
    return (
        np.stack([O, G, H, M, u, K, L, -H, v, -J, -K, G, t, -v, u, O], axis=1).reshape(N, 4, 4)
        % p
    )


def sign(a):
    return (-1) ** sum(i > j for i, j in combinations(a, 2))


def trace(entries, K):
    X, D = differential(entries, K)
    A = [dg(X, t) for t in D]
    three = {}
    four = {}
    for i, j, k in combinations(range(9), 3):
        three[i, j, k] = np.trace(A[i] @ (A[j] @ A[k] - A[k] @ A[j]), axis1=1, axis2=2) % p
    for I in combinations(range(9), 4):
        four[I] = (
            sum(
                sign(a) * D[a[0], :, 7] * D[a[1], :, 8] * D[a[2], :, 9] * D[a[3], :, 10]
                for a in permutations(I)
            )
            % p
        )
    tests = np.stack([value(m) for m in labels])
    rows = []
    for i, j in combinations(range(5, 9), 2):
        I = (0, 1, 2, 3, 4, i, j)
        total = np.zeros(N, dtype=np.int64)
        for a in combinations(I, 3):
            b = tuple(x for x in I if x not in a)
            total += sign(a + b) * three[a] * four[b]
        rows.append((tests @ total % p).tolist())
    M = nmod_mat(rows[:5], p)
    assert M.det() == 3 and not any(rows[5])
    print("Six pairs", rows, "minor", M.det())


if __name__ == "__main__":
    v, g = data()
    trace(v, motions(g))
