"""Two normal speeds and the extension through order three.

Python 3.10+, NumPy, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

import numpy as np
from cyclic_prym_spatial_determinant import (
    basis,
    columns,
    curve,
    inv,
    mat,
    mon,
    multiples,
    p,
    pivots,
    plus,
    zero,
)

k = 5 * pow(7, -1, p) % p
rho = 3
first = (3, 2)
second = (0, 2)


def shift(n, weight, s):
    return np.array(
        [
            [int(t == plus(u, mon(s))) for u in basis(4, (3, weight[1]))]
            for t in basis(n, weight)
        ],
        dtype=np.int64,
    )


def change(n, w, coeffs):
    out = [{} for _ in range(11)]
    for (j, t), c in zip(columns(n, w), coeffs, strict=True):
        out[j][t] = int(c)
    return out


def solve(grad):
    C = multiples(grad, 5, first)
    E = multiples(grad, 6, second)
    A = (
        np.block(
            [
                [shift(5, first, "v"), -C, np.zeros((8, 10), dtype=np.int64)],
                [shift(6, second, "uw"), np.zeros((12, 5), dtype=np.int64), E],
            ]
        )
        % p
    )
    rhs = np.array(
        [0] * 8 + [k * int(t == mon("uvvvyw")) for t in basis(6, second)], dtype=np.int64
    )
    row = basis(5, first).index(mon("xxwww"))
    assert not A[row].any() and not rhs[row]
    keep = [j for j in range(len(A)) if j != row]
    d = int(mat(A[keep]).det())
    assert d == 7
    ans = inv(A[keep]) @ rhs[keep] % p
    assert not ((A @ ans - rhs) % p).any()
    assert ans[:4].tolist() == [12, 10, 1, 2]
    for b in (second, (0, 1)):
        U = np.column_stack((multiples(grad, 6, b), shift(6, b, "uw")))
        assert mat(U).rank() == 12
    I = multiples(grad, 6, zero)
    target = np.array([k * int(t in (mon("uuuvvv"), mon("vvvvxy"))) for t in basis(6, zero)])
    piv = pivots(I)
    corr = np.zeros(I.shape[1], dtype=np.int64)
    corr[piv] = inv(I[:, piv]) @ target % p
    assert not ((I @ corr - target) % p).any()
    print("Minor and quartic", d, ans[:4].tolist())
    return (
        dict(zip(basis(4, first), ans[:4])),
        change(5, first, ans[4:9]),
        change(6, second, ans[9:]),
        change(6, zero, corr),
    )


def evaluate(f, z):
    return sum(int(a) * int(np.prod(z**m)) for m, a in f.items()) % p


def double(D, a, b):
    I = np.eye(len(D), dtype=np.int64)
    return np.block([[D, a * I], [b * I, -D]]) % p


def differential(seed, delta, z):
    # Determinant tensor the cubic pair. Take the derivative in delta.
    def entries(V):
        entries = [evaluate(f, z) for f in V]
        return np.array(entries[:9]).reshape((3, 3)), *entries[9:]

    N, h, i = entries(seed)
    dN, dh, di = entries(delta)

    def adj(M):
        return np.cross(M[[1, 2, 0]], M[[2, 0, 1]]).T % p

    Y = np.zeros((3, 3), dtype=np.int64)
    D = double(np.block([[Y, N], [adj(N), Y]]), h, i)
    B = (adj(N + dN) - adj(N) - adj(dN)) % p
    dD = double(np.block([[Y, dN], [B, Y]]), dh, di)
    return D, dD


def blocks(seed, sol, z):
    # Point checks of the matrix identities, additional to the polynomial tests.
    u, v, x, y, w = z
    a, A, B, C = sol
    D, Q = differential(seed, A, z)
    D1 = differential(seed, B, z)[1] + differential(seed, C, z)[1]
    L = k * (u**3 + u * y * w + v * x * y) % p
    b = u * w % p
    I = np.eye(len(D), dtype=np.int64)
    f = evaluate(a, z)
    assert not ((D @ Q + Q @ D - v * f * I) % p).any()
    H = double(D, f, 0)
    K = double(D1, 0, b)
    U = np.eye(len(H), dtype=np.int64)
    Z = np.zeros_like(D)
    speed = np.block([[v * I, (1 - rho) * Q], [Z, rho * v * I]]) % p
    assert not ((H @ speed - speed @ H) % p).any()
    assert not ((speed @ speed @ speed - v**3 * U) % p).any()
    assert not ((H @ K + K @ H - v**3 * L * U) % p).any()
    obstruction = (K @ speed - speed @ K)[len(D) :, : len(D)] % p
    assert not ((obstruction - (1 - rho) * b * v * I) % p).any()


def main():
    assert rho != 1 and pow(rho, 3, p) == 1
    series, grad = curve()
    sol = solve(grad[0])
    rng = np.random.default_rng(149)
    for z in rng.integers(0, p, size=(32, 5)):
        blocks(series[0], sol, z)
    print("Commutator, cube, spatial square and fourth coefficient checked")


if __name__ == "__main__":
    main()
