"""One moment on the original sextic, cyclic-prym-wave-mellin.md.

Uses SymPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement, product
from math import comb, factorial, prod

import sympy as sp
from flint import nmod_mat


PRIME = 1009
D = (
    (3, 1, 1, 1, 0),
    (3, 0, 0, 0, 0),
    (2, 0, 1, 1, 2),
    (1, 1, 0, 3, 1),
    (1, 0, 0, 1, 1),
    (0, 1, 1, 1, 0),
)
B = sp.Matrix(D).T / 6
Q = sp.Matrix([0, 2, -1, -1, 1])
KERNEL = sp.Matrix([-2, 2, 1, 1, -3, 1])
K = sp.Rational(5, 7)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def grid(n):
    return [
        tuple(m.count(i) for i in range(6))
        for d in range(n + 1)
        for m in combinations_with_replacement(range(6), d)
    ]


def lattice():
    J = B.col_join(sp.ones(1, 6))
    assert J.rank() == J[:, :-1].rank() == 5
    assert Q.T * B == sp.zeros(1, 6)
    assert J * KERNEL == sp.zeros(6, 1)
    residues = [(0,) * 5]
    seen = set(residues)
    for r in residues:
        for d in D:
            s = tuple((a + b) % 6 for a, b in zip(r, d, strict=True))
            if s not in seen:
                seen.add(s)
                residues.append(s)
    assert len(seen) == 432
    assert all(dot(Q, r) % 6 == 0 and sum(r) % 3 == 0 for r in residues)
    labels = []
    for u, v, T, x, y, w in product(range(5), repeat=6):
        if u + v + T + x + y + w != 6 or (u + 2 * w) % 3 or (x + y + w) % 2 == 0 or T % 3 == 2:
            continue
        L = tuple(i + 1 for i in (u, v, x, y, w))
        assert dot(Q, L) % 6 in (2, 4)
        labels.append((L, T))
    assert len(labels) == 67
    print("Labels 67, residues 432, two kernels and rank 5")
    return J


def shift(J, a):
    assert dot(a, Q) == 0
    sol = next(iter(sp.linsolve((J[:, :-1], a.col_join(sp.zeros(1, 1))))))
    v = sp.Matrix([*sol, 0])
    assert B * v == a and sum(v) == 0
    return v


def checks(J):
    # Recover a vector coefficient and its divergence from the six mixed entries.
    # The vector is U=X^a*b. Work over the rationals.
    a = sp.Matrix([2, 0, 1, 0, 1])
    b = sp.Matrix([2, -3, 4, 1, 6])
    rho = sp.Matrix([3, 1, 1, 1, 0])
    alpha = (sp.Matrix([4, 1, 4, 1, 1]) + rho) / 6
    psi = dot(a + alpha, b)
    y = sp.ones(6, 1) * psi - B.T * b
    assert dot(KERNEL, y) == 0
    M = sp.ones(6, 1).row_join(-B.T)
    base = M[:, :5]
    sol = next(iter(sp.linsolve((base, y))))
    b0 = sp.Matrix([*sol[1:], 0])
    assert b0 != b and sol[0] == psi
    assert b0 + Q * (sol[0] - dot(a + alpha, b0)) / dot(a + alpha, Q) == b

    slopes = [sp.Matrix(t) for t in ((0, 1, 2, 1, 1), (1, 0, 0, 1, 1), (3, 0, 0, 0, 0))]
    weights = [1, 3, -2]
    for t in slopes:
        assert dot(shift(J, t), y) == -dot(t, b)
    m = sp.Matrix([1, 0, 2, -3, 1, 5])
    A = alpha + B * m
    c = sum(A) - 1 - sum(m)

    def L(x):
        n = sum(x)
        val = (-1) ** n * prod(sp.rf(i, j) for i, j in zip(A, x, strict=True)) / sp.rf(c, n)
        return val, val / (c + n)

    # Test (4) without using its reduction to the vector product rule.
    # P_0 = X^a (psi + sum_i (psi-b_i) X_i).
    def moment(t):
        x = a + t
        v, w = L(x)
        return (
            psi * v
            + sum((psi - b[i]) * L(x + sp.eye(5)[:, i])[0] for i in range(5))
            + dot(m, y) * w
        )

    sums = {tuple(sp.zeros(5, 1)): 1}
    for n in range(1, 10):
        total = 0
        nxt = {}
        for index, mult in sums.items():
            t = sp.Matrix(index)
            # The derivative row pairs to -dot(shift(t),y).
            r = -dot(shift(J, t), y)
            total += mult * (moment(t) - r * L(a + t)[1])
            for p, g in zip(slopes, weights, strict=True):
                it = tuple(t + p)
                nxt[it] = nxt.get(it, 0) + mult * g
        assert total == 0
        sums = nxt
    print("Vector reconstructed, nine propagated sums with a three-term slope")


def example():
    u, v, x, y, w = z = sp.symbols("u v x y w")
    X = [s**6 for s in z]
    Y = [K * prod(s**e for s, e in zip(z, d, strict=True)) for d in D]
    F = 1 + sum(X) + sum(Y)

    def E(p):
        return sum(i * sp.diff(p, i) for i in z[1:]) / 6

    e = sp.Matrix([3, 6, 2, 1, 4, 3]) / 6
    d = 1 + X[0] + dot(e, Y)
    assert sp.expand(F - E(F) - d) == 0
    assert sp.expand(36 * E(d) - dot([9, 0, 8, 5, 8, 9], Y)) == 0
    assert sp.expand((1 + X[0] + Y[1]) * (1 + X[0] - Y[1]) - (1 + X[0]) ** 2 + K**2 * X[0]) == 0
    assert sp.expand(Y[1] * Y[5] - K * Y[0]) == 0
    assert sp.expand(Y[4] ** 3 * Y[5] - K**2 * Y[2] * Y[3]) == 0
    # Distinct translates of D, recorded by the six exponents of a primitive root.
    assert len({tuple(dot(d, t) % 6 for d in D) for t in product(range(6), repeat=5)}) == 432
    print("Mixed family, two collapses, 432 factors, defect 9 0 8 5 8 9")


def ranks(n, rank):
    # Extra homogenizing variable follows the five spatial ones.
    def lift(d):
        return (*d, 6 - sum(d))

    V = tuple(tuple(6 * int(i == j) for i in range(6)) for j in range(6)) + tuple(map(lift, D))
    columns = list(combinations_with_replacement(range(12), n))
    idx = {m: i for i, m in enumerate(columns)}
    a = [4, 1, 4, 1, 1, 1 - 6 * n]
    rows = []
    for m in combinations_with_replacement(range(12), n - 1):
        for i in range(5):
            vec = [0] * len(columns)
            d = a[i] + sum(V[r][i] for r in m)
            for j, w in enumerate(V):
                vec[idx[tuple(sorted((*m, j)))]] = (d - w[i]) % PRIME
            rows.append(vec)
    div = nmod_mat(rows, PRIME)
    pts = []
    for m in grid(n):
        d = [
            c + sum(l * w[i] for l, w in zip(m, V[6:], strict=True)) for i, c in enumerate(a)
        ] + [-6 * l for l in m]
        # Evaluate the homogenized factorials scaled by 6^n.
        pts.append(
            [prod(d[j] + 6 * e[:k].count(j) for k, j in enumerate(e)) % PRIME for e in columns]
        )
    mat = nmod_mat(pts, PRIME)
    assert div.rank() == rank
    assert mat.rank() == len(columns) - rank == comb(6 + n, 6)
    assert (mat * div.transpose()).rank() == 0
    print("Ranks", n, len(columns), rank, len(columns) - rank)


def rising(c, r):
    if r == -1:
        return pow(c - 1, -1, PRIME)
    return prod(c + j for j in range(r)) % PRIME


def inverse(n, det, idet, distinct):
    pts = grid(n)
    size = len(pts)
    c = [
        (5 * pow(6, -1, PRIME) - sum(e[j] for j in (1, 4, 5)) * pow(2, -1, PRIME)) % PRIME
        for e in pts
    ]
    H = nmod_mat(size, size, PRIME)
    I = nmod_mat(size, size, PRIME)
    for i, e in enumerate(pts):
        for j, m in enumerate(pts[: i + 1]):
            if any(r < s for r, s in zip(e, m, strict=True)):
                continue
            r = sum(e)
            h = sum(m)
            H[i, j] = (
                prod(comb(v, u) * factorial(u) for v, u in zip(e, m, strict=True))
                * pow(rising(c[i], h), -1, PRIME)
                % PRIME
            )
            den = prod(factorial(u) * factorial(v - u) for v, u in zip(e, m, strict=True))
            I[i, j] = (
                (c[i] + r - 1) * rising(c[j], r - 1) * (-1) ** (r - h) * pow(den, -1, PRIME)
            ) % PRIME
    check = H * I
    assert all(int(check[i, j]) == (i == j) for i in range(size) for j in range(size))
    assert H.det() == det and I.det() == idet
    images = {
        tuple(sum(l * w[i] for l, w in zip(e, D, strict=True)) for i in range(5)) for e in pts
    }
    assert len(images) == distinct
    print("Inverse", n, size, det, idet, distinct)


if __name__ == "__main__":
    checks(lattice())
    example()
    for n, rank in enumerate((5, 50, 280, 1155), 1):
        ranks(n, rank)
    for n, data in enumerate(
        ((870, 813, 7), (169, 203, 27), (661, 490, 77), (436, 81, 180), (341, 793, 366)), 1
    ):
        inverse(n, *data)
