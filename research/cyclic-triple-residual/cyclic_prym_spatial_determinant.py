"""A determinant curve and its mixed trace, reduced at 13.

Python 3.10+, NumPy, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from functools import cache
from itertools import combinations_with_replacement, product
import numpy as np
from flint import nmod_mat

p = 13
symbols = "uvxyw"
weights = [(2, 0), (0, 0), (3, 1), (3, 2), (1, 0)]
zero = (0, 0)
odd = (3, 0)
slots = [(2, (2 * ((i + j) % 3), 0)) for i, j in product(range(3), repeat=2)] + [(3, odd)] * 2
order = 16


def mon(word):
    return tuple(word.count(c) for c in symbols)


def add(a, b):
    return (a[0] + b[0]) % 6, (a[1] + b[1]) % 3


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


@cache
def basis(n, w):
    out = []
    for word in combinations_with_replacement(symbols, n):
        a = mon(word)
        if (
            tuple(sum(j * t[h] for j, t in zip(a, weights)) % q for h, q in enumerate((6, 3)))
            == w
        ):
            out.append(a)
    return out


def combine(terms):
    out = {}
    for t, c in terms:
        out[t] = (out.get(t, 0) + c) % p
    return {t: c for t, c in out.items() if c}


def times(f, g):
    return combine((plus(t, u), x * y) for t, x in f.items() for u, y in g.items())


def seed():
    a = [{mon("vv"): -1, mon("xy"): -j} for j in (4, 12, 10)]
    b = [{mon("ww"): -1, mon("uv"): -j} for j in (2, 6, 5)]
    c = [{mon("uu"): -j} for j in (3, 2, 11)]
    h = {mon("xxx"): 1, mon("yyy"): 4, mon("uvw"): 6}
    i = {mon("xxx"): 1, mon("yyy"): 10, mon("uvw"): -6}
    return [a[0], b[1], c[2], b[2], c[0], a[1], c[1], a[2], b[0], h, i]


def target():
    k = 5 * pow(7, -1, p) % p
    return {mon(c * 6): 1 for c in symbols} | {mon(t): k for t in ("uuuvxy", "uuxyww", "uvyyyw")}


def gradient(series, n):
    # Coefficient of order n in the nine cofactors and the last pair, reversed.
    out = []
    for i, j in product(range(3), repeat=2):
        a, b = [3 * ((i + h) % 3) for h in (1, 2)]
        x, y = [(j + h) % 3 for h in (1, 2)]
        out.append(
            combine(
                (t, s * c)
                for r in range(n + 1)
                for d, e, s in ((a + x, b + y, 1), (a + y, b + x, -1))
                for t, c in times(series[r][d], series[n - r][e]).items()
            )
        )
    return out + [series[n][10], series[n][9]]


def value(series, grad, n):
    return combine(
        (t, c)
        for r in range(n + 1)
        for j in (0, 1, 2, 9)
        for t, c in times(grad[r][j], series[n - r][j]).items()
    )


def columns(n, w):
    return [(i, u) for i, (d, a) in enumerate(slots) for u in basis(n - 6 + d, add(a, w))]


def multiples(g, n, w):
    return (
        np.array(
            [[g[i].get(minus(t, u), 0) for i, u in columns(n, w)] for t in basis(n, w)],
            dtype=np.int64,
        )
        % p
    )


def mat(a):
    return nmod_mat(a.tolist(), p)


def inv(a):
    return np.array(mat(a).inv().tolist(), dtype=np.int64)


def curve():
    series = [seed()]
    grad = [gradient(series, 0)]
    assert value(series, grad, 0) == target()
    C = columns(6, zero)
    fixed = [
        (j, mon(t))
        for j, t in ((0, "vv"), (1, "ww"), (3, "ww"), (5, "vv"), (9, "xxx"), (9, "yyy"))
    ]
    keep = [j for j, a in enumerate(C) if a not in fixed]
    J = multiples(grad[0], 6, zero)[:, keep]
    assert J.shape == (17, 17) and int(mat(J).det()) == 10
    inverse = inv(J)
    for n in range(1, order):
        coeff = [{} for _ in slots]
        series.append(coeff)
        if n == 1:
            coeff[9][mon("yyy")] = 1
        grad.append(gradient(series, n))
        err = value(series, grad, n)
        dx = -inverse @ np.array([err.get(t, 0) for t in basis(6, zero)]) % p
        for i, c in zip(keep, dx):
            j, u = C[i]
            coeff[j][u] = int(c)
        grad[n] = gradient(series, n)
        assert not value(series, grad, n)
    return series, grad


def pivots(a):
    rref, r = mat(a).rref()
    return [np.flatnonzero(row)[0] for row in rref.tolist()[:r]]


def quotient(grad, n, w):
    # Normalize a basis of the left kernel by the complementary rows.
    J = [multiples(g, n, w) for g in grad]
    A = J[0]
    I = pivots(A)
    L = pivots(A.T)
    H = [j for j in range(len(A)) if j not in L]
    B = inv(A[np.ix_(L, I)])
    X = np.zeros((order, len(H), len(A)), dtype=np.int64)
    X[0][:, H] = np.eye(len(H), dtype=int)
    X[0][:, L] = -A[H, :][:, I] @ B % p
    assert not (X[0] @ A % p).any()
    for k in range(1, order):
        q = sum(X[k - h] @ J[h] for h in range(1, k + 1)) % p
        X[k][:, L] = -q[:, I] @ B % p
        assert not ((X[k] @ A + q) % p).any()
    return A.shape, len(I), X


def partial(f, j):
    u = mon(symbols[j])
    return {minus(t, u): c * t[j] % p for t, c in f.items() if t[j]}


def total(f, velocity):
    # Last exterior direction is the curve parameter.
    return {
        (1 << j, t): c
        for j, g in enumerate([partial(f, r) for r in range(5)] + [velocity])
        for t, c in g.items()
        if c
    }


@cache
def sign(a, b):
    return (-1) ** sum((b & ((1 << i) - 1)).bit_count() for i in range(6) if (a >> i) & 1)


def wedge(A, B):
    return combine(
        ((a | b, plus(t, u)), sign(a, b) * x * y)
        for (a, t), x in A.items()
        for (b, u), y in B.items()
        if not a & b
    )


def direct(series, grad):
    # tr(dM d(adj M) dM d(adj M)) dh di, up to a nonzero factor.
    U = [total(f, v) for f, v in zip(*series[:2])]
    V = [total(f, v) for f, v in zip(*grad[:2])]
    A = {
        (i, j): combine(
            item for k in range(3) for item in wedge(U[3 * i + k], V[3 * j + k]).items()
        )
        for i, j in product(range(3), repeat=2)
    }
    B = combine(
        item for i, j in product(range(3), repeat=2) for item in wedge(A[i, j], A[j, i]).items()
    )
    R = wedge(B, wedge(U[9], U[10]))
    assert R and all(mask == 63 and t in basis(13, odd) for mask, t in R)
    test = times({t: c for (_, t), c in R.items()}, {mon("uuuvxxx"): 1})
    rows = basis(20, zero)
    indices = {t: j for j, t in enumerate(rows)}
    J = []
    for j, w in enumerate(weights):
        dg = partial(target(), j)
        for t in basis(15, w):
            col = [0] * len(rows)
            for u, c in dg.items():
                col[indices[plus(t, u)]] = c
            J.append(col)
    assert nmod_mat(J, p).rank() == 613
    assert set(test) <= set(rows)
    J.append([test.get(t, 0) for t in rows])
    assert nmod_mat(J, p).rank() == len(rows) == 614


def main():
    series, grad = curve()
    print("Slice determinant", 10)
    for n, w, shape, rank, span in (
        (7, odd, (20, 31), 19, 16),
        (6, odd, (13, 12), 12, 13),
        (6, (0, 1), (12, 10), 10, 11),
        (6, (0, 2), (12, 10), 10, 11),
    ):
        dims, r, X = quotient(grad, n, w)
        a = mat(X.reshape(-1, dims[0])).rank()
        assert (dims, r, a) == (shape, rank, span)
        print(n, w, dims, r, a)
        if n == 7:
            assert X[0, 0, basis(n, w).index(mon("uuuvxxx"))] == 10
            v = [i for i, t in enumerate(basis(n, w)) if t[1]]
            assert len(v) == 13 and mat(X[:, 0, v]).rank() == 13
        if w == (0, 2):
            assert X[0, :, basis(n, w).index(mon("uvvvyw"))].tolist() == [4, 11]
    direct(series, grad)
    print("Direct degree 20 test", 613, 614)


if __name__ == "__main__":
    main()
