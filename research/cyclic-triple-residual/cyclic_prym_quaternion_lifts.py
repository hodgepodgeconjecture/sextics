"""Full deformation spaces at the rank-five quaternion point.

Python 3.10+, NumPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from functools import cache
from itertools import combinations_with_replacement, product
import numpy as np
from flint import nmod_mat

from cyclic_prym_quaternion import add, columns, data, mon, motions, mul, p, slots, weights, z

entries, grad = data()
Y, r, s, d, A, B, C, f, g, h, i = entries
cuts = entries[7:]
off = (0, 1, 1, 2)
wt = (0, 0, 3, 3)
pairs = list(product(range(4), repeat=2))
one = {"": 1}
zero = {}


def zeros(*shape):
    return np.zeros(shape, dtype=np.int64)


def mat(A):
    return nmod_mat((A % p).tolist(), p)


def array(A):
    return np.array(A.tolist(), dtype=np.int64)


def rank(A):
    return mat(A).rank() if A.size else 0


def kernel(A):
    if A.shape[0] == 0:
        return np.eye(A.shape[1], dtype=np.int64)
    M, n = mat(A).nullspace()
    return array(M)[:, :n]


def pivots(A):
    if not A.size:
        return []
    M, n = mat(A).rref()
    return [next(j for j, v in enumerate(row) if v) for row in M.tolist()[:n]]


def inverse_on_image(A):
    B = zeros(A.shape[1], A.shape[0])
    cs = pivots(A)
    if cs:
        rs = pivots(A[:, cs].T)
        B[np.ix_(cs, rs)] = array(mat(A[np.ix_(rs, cs)]).inv())
    return B


@cache
def words(n, w):
    if n < 0:
        return ()
    return tuple(
        "".join(m)
        for m in combinations_with_replacement(z, n)
        if sum(weights[x] for x in m) % 6 == w % 6
    )


def relations(n, w, polys, types):
    ms = words(n, w)
    indices = {m: j for j, m in enumerate(ms)}
    cols = [(j, m) for j, (l, a) in enumerate(types) for m in words(n - l, (w - a) % 6)]
    U = zeros(len(ms), len(cols))
    for b, (j, m) in enumerate(cols):
        for t, c in polys[j].items():
            U[indices[mon(m, t)], b] = c
    return U, cols


def regular():
    for w in range(6):
        U, _ = relations(9, w, cuts + [{"v": 1}], slots[7:] + [(1, 0)])
        assert rank(U) == U.shape[0]
    # All rotation-invariant sextics of weights zero and three without T
    # are in the spatial ideal of the nine remaining slot derivatives.
    types = [(6 - n, -w) for n, w in slots[1:]]
    for w in (0, 3):
        U, _ = relations(6, w, grad[1:], types)
        assert rank(U) == U.shape[0]
    print("Regular cuts and both spatial sextic ideals verified")


@cache
def frame(n, w):
    # The quotient by the four cuts, represented by a monomial basis.
    ms = words(n, w)
    if not ms:
        return (), zeros(0, 0)
    U, _ = relations(n, w, cuts, slots[7:])
    Q = kernel(U.T).T
    if not Q.size:
        return (), zeros(0, len(ms))
    reduced, k = mat(Q).rref()
    L = array(reduced)
    piv = [next(j for j, v in enumerate(row) if v) for row in L[:k]]
    return tuple(ms[j] for j in piv), L[:k]


def entry(a, n, w):
    j, k = divmod(a, 4)
    return n + off[k] - off[j], (w + wt[k] - wt[j]) % 6


@cache
def basis(n, w):
    return [(a, m) for a in range(16) for m in frame(*entry(a, n, w))[0]]


def expand(q, n, w):
    M = [{} for _ in range(16)]
    for (a, m), c in zip(basis(n, w), q):
        if c:
            M[a][m] = int(c)
    return M


@cache
def reduction(n, w):
    return {t: v for t, v in zip(words(n, w), frame(n, w)[1].T)}


def project(M, n, w):
    L = []
    for a, X in enumerate(M):
        e = entry(a, n, w)
        v = zeros(len(frame(*e)[0]))
        for m, c in X.items():
            v += c * reduction(*e)[m]
        L.extend(v)
    return np.array(L, dtype=np.int64) % p


def linear(U, V, c=1):
    return [add(x, mul(c, y)) for x, y in zip(U, V)]


def scale(x, M):
    return [mul(x, m) for m in M]


def compose(M, N):
    return [add(*(mul(M[4 * x + l], N[4 * l + y]) for l in range(4))) for x, y in pairs]


Id = [one if j == k else zero for j, k in pairs]
delta = add(mul(A, C), mul(-1, B, B))
G = add(mul(A, r), mul(B, s))
H = add(mul(B, r), mul(C, s))
Gamma = [
    zero,
    G,
    H,
    mul(-1, d, delta),
    r,
    mul(B, d),
    mul(C, d),
    mul(-1, H),
    s,
    mul(-1, A, d),
    mul(-1, B, d),
    G,
    d,
    mul(-1, s),
    r,
    zero,
]


def right():
    E = [
        zero,
        A,
        B,
        zero,
        one,
        zero,
        zero,
        B,
        zero,
        zero,
        zero,
        mul(-1, A),
        zero,
        zero,
        {"": -1},
        zero,
    ]
    L = [
        zero,
        B,
        C,
        zero,
        zero,
        zero,
        zero,
        C,
        one,
        zero,
        zero,
        mul(-1, B),
        zero,
        one,
        zero,
        zero,
    ]
    N = linear(compose(L, E), scale(B, Id), -1)
    for M in E, L, N:
        assert not any(linear(compose(Gamma, M), compose(M, Gamma), -1))
    return [(Id, 0, 0), (E, 1, 0), (L, 1, 3), (N, 2, 3)]


@cache
def differential(n, w, sign):
    # Gamma X + sign * X Gamma on the quotient.
    a = basis(n, w)
    M = zeros(len(basis(n + 3, w)), len(a))
    for j, (b, m) in enumerate(a):
        X = [zero] * 16
        X[b] = {m: 1}
        U = linear(compose(Gamma, X), compose(X, Gamma), sign)
        M[:, j] = project(U, n + 3, w)
    return M


def cohomology(n, w):
    A = differential(n - 3, w, 1)
    B = differential(n, w, -1)
    assert not (B @ A % p).any()
    spans = []
    for M, l, u in right():
        sp = [project(scale({x: 1}, M), n, w) for x in frame(n - l, (w - u) % 6)[0]]
        spans.append(np.column_stack(sp))
    Q = np.column_stack(spans)
    assert not (B @ Q % p).any()
    return (
        len(basis(n, w)),
        rank(A),
        rank(B),
        rank(np.column_stack((A, spans[0]))) - rank(A),
        rank(np.column_stack((A, Q))) - rank(A),
    )


def check_ranks():
    expected = {
        (6, 0): (208, 80, 119, 0, 0),
        (4, 3): (141, 31, 101, 7, 9),
        (5, 0): (180, 57, 117, 4, 4),
        (5, 3): (179, 57, 116, 1, 2),
        (4, 0): (141, 30, 103, 6, 8),
        (6, 3): (210, 82, 120, 0, 0),
    }
    for (n, w), ranks in expected.items():
        actual = cohomology(n, w)
        assert actual == ranks, (n, w, actual)
        print("Even term", n, w, actual)
    for n, w, u in [(3, 0, 12), (1, 3, 1), (2, 0, 4), (2, 3, 3), (1, 0, 0), (3, 3, 12)]:
        assert rank(differential(n - 3, w, -1)) == u
    assert (len(basis(0, 0)), len(basis(0, 3))) == (13, 12)
    assert len(basis(3, 0)) == 99
    A = differential(7, 3, 1)
    B = differential(10, 3, -1)
    assert (A.shape[0], rank(A), rank(B)) == (240, 119, 120)


def directions():
    B = differential(0, 0, -1)
    Z = kernel(differential(3, 0, 1))
    piv = [j - B.shape[1] for j in pivots(np.column_stack((B, Z))) if j >= B.shape[1]]
    return Z[:, piv]


def known():
    K = motions(grad)
    col = columns(0)
    for v in K.T:
        V = [{m: int(t) for (l, m), t in zip(col, v) if l == j and t} for j in range(11)]
        y, u, w, t, a, b, c, *_ = V
        assert not y
        F = add(mul(a, r), mul(A, u), mul(b, s), mul(B, w))
        J = add(mul(b, r), mul(B, u), mul(c, s), mul(C, w))
        L = mul(-1, add(mul(t, delta), mul(d, add(mul(a, C), mul(A, c), mul(-2, B, b)))))
        D = add(mul(B, t), mul(b, d))
        X = [
            zero,
            F,
            J,
            L,
            u,
            D,
            add(mul(C, t), mul(c, d)),
            mul(-1, J),
            w,
            mul(-1, add(mul(A, t), mul(a, d))),
            mul(-1, D),
            F,
            t,
            mul(-1, w),
            u,
            zero,
        ]
        yield X, V[7], V[9]


@cache
def division(n, w):
    M, col = relations(n, w, cuts, slots[7:])
    return col, M, inverse_on_image(M)


def lift(X):
    H = linear(compose(Gamma, X), compose(X, Gamma))
    out = [[{} for _ in range(16)] for _ in cuts]
    for j, b in enumerate(H):
        l = entry(j, 6, 0)
        col, M, R = division(*l)
        c = -np.array([b.get(m, 0) for m in words(*l)], dtype=np.int64)
        a = R @ c % p
        assert not ((M @ a - c) % p).any()
        for (k, m), v in zip(col, a):
            if v:
                out[k][j][m] = int(v)
    return out


def mixed():
    K = directions()
    assert K.shape == (99, 7)
    U = list(known())
    V = np.column_stack([project(X, 3, 0) for X, _, _ in U])
    B = differential(0, 0, -1)
    Z = np.column_stack((K, B))
    D = inverse_on_image(Z) @ V % p
    assert not ((Z @ D - V) % p).any()
    D = D[:7]
    assert rank(D) == 4

    # The top quotient is one-dimensional. Any nonzero row of its
    # evaluations works after projection modulo the image from degree 7.
    C = kernel(differential(7, 3, 1).T).T
    probes = frame(4, 3)[0]
    Y = zeros(len(probes), 4, 7, C.shape[0])
    for j, x in enumerate(K.T):
        X = expand(x, 3, 0)
        J = lift(X)
        for l, (v, df, dh) in enumerate(U):
            M = linear(compose(v, X), linear(scale(df, J[0]), scale(dh, J[2])))
            assert not (differential(6, 0, -1) @ project(M, 6, 0) % p).any()
            for b, m in enumerate(probes):
                Y[b, l, j] = C @ project(scale({m: 1}, M), 10, 3) % p
    L = Y.reshape(-1, C.shape[0])
    assert rank(L) == 1
    A = Y[:, :, :, pivots(L)[0]]
    R = A @ D % p
    assert not ((R + R.transpose(0, 2, 1)) % p).any()
    r = rank(A.reshape(len(probes), -1))
    s = rank(R.reshape(len(probes), -1))
    H = kernel(R.reshape(len(probes), -1).T).T
    enlarged = H @ A.reshape(len(probes), -1) % p
    t = rank(enlarged.reshape(-1, 7))
    assert (r, s, t) == (7, 5, 3)
    print("Mixed trace, original slice, new columns", r, s, t)


if __name__ == "__main__":
    regular()
    check_ranks()
    mixed()
