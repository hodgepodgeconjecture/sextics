"""Check the algebraic pencil for levels over the a-line.

Use Python 3.10+, NumPy, SymPy, python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

import numpy as np
from cyclic_prym_wave_nodal import arr, critical, mat, piv, quotient
from cyclic_prym_wave_series import level_free, plane
from cyclic_prym_wave_transport import fixed, inv, p

# Determinants of the 180-row systems at a=1, z=3,...,20.
dets = (64, 2, 360, 765, 659, 350, 717, 966, 390, 573, 770, 391, 807, 138, 475, 770, 118, 774)


def columns(extra):
    out = []
    j = 0
    for h in (0, 1):
        for _, a, b in plane(4 - h):
            n = a + b + h
            low = (2 * n - 8) // 3 + 1
            t = (n + h - 7) // 2 + 1
            high = 2 - h - 2 * t + extra
            out.extend((j, e, t) for e in range(low, high + 1))
            j += 1
    assert j == 25
    return out


def evaluate(z, cols):
    k = 5 * inv(7) % p
    D = (z * z - 4 - 4 * k * k) % p
    assert D and z
    E = np.zeros((25, len(cols)), dtype=np.int64)
    for i, (j, e, t) in enumerate(cols):
        E[j, i] = pow(z, e, p) * pow(D, t, p) % p
    return E


def lift(z, det):
    (I, Iz, Ia), (J, Jz, Ja), _ = fixed(z, 1)
    data = I, J, Iz, Jz, Ia, Ja
    if z in (8, 9):
        H, f = critical(I, J, I.resultant(J, 1))
        _, _, rep, L, _, _ = quotient(H, f, *data)
        critical_values = mat(rep(L)).charpoly()
    else:
        critical_values = None

    V, _, ind = level_free(*data, det=det)
    M = arr(V)

    def rows(i, d):
        return M[[ind[i, t] for t in plane(d)]]

    N = np.vstack([rows(3, 4), rows(7, 3)])
    b = rows(9, 1)
    C = rows(10, 5)
    gamma = 27 * z * z % p
    e = int(I[0, 1, 1])
    assert not b[2].any() and not ((3 * gamma * b[1] + e * C[-1]) % p).any()
    W = np.vstack([2 * C, np.pad(b, ((0, 7), (0, 0)))])
    assert mat(W[:, 25:]).rank() == 22
    return N, W, critical_values


def matrices():
    small, big = columns(0), columns(1)
    assert len(small) == 124 and len(big) == 149
    assert len([i for i, _, _ in small if i <= 17]) == 108
    A = np.zeros((56 * 18, 397 + 31 * 18), dtype=np.int64)
    B = np.zeros_like(A)
    polys = []
    for i, det in enumerate(dets):
        z = i + 3
        N, W, f = lift(z, det)
        if f is not None:
            polys.append(f)
        M = evaluate(z, small)
        R = evaluate(z, big)
        first = slice(56 * i, 56 * i + 25)
        last = slice(56 * i + 25, 56 * (i + 1))
        # Input stack (f_a, g, f_z, 18 pairs of outputs).
        V = np.zeros((56, A.shape[1]), dtype=np.int64)
        V[:25, 248:397] = R
        V[25:, 397 + i * 31 : 397 + (i + 1) * 31] = np.eye(31, dtype=np.int64)
        A[first, :124] -= M
        A[first, :] += N @ V
        A[last, 124:248] -= np.vstack([M[:15], np.zeros((6, 124), np.int64), M[15:]])
        A[last, :] += np.vstack([-2 * V[35:], V[25:35]])
        B[last, :] = W @ V
    assert len(polys) == 2 and polys[0].gcd(polys[1]) == 1
    print("Disjoint critical spectra, 124 and 149 coefficients")
    return A % p, B % p


def check():
    M, B = matrices()
    assert M.shape == (1008, 955)
    A = (M + 580 * B) % p
    cols = piv(mat(A))
    assert sorted(set(range(955)) - set(cols)) == [941, 946]
    A, B = A[:, cols], B[:, cols]
    rows = piv(mat(A).transpose())
    assert len(rows) == 953 and mat(B).rank() == 396
    T = mat(A[rows]).solve(mat(B[rows]))
    assert mat(A[rows]) * T == mat(B[rows])
    R = mat(B) - mat(A) * T
    X = mat(arr(R)[piv(R.transpose())])
    stack = arr(X)
    ranks = []
    for i in range(6):
        if i:
            X = X * T
            stack = np.vstack([stack, arr(X)])
        ranks.append(mat(stack).rank())
    assert ranks == [55, 110, 165, 220, 275, 286]
    print("Pencil rank", len(cols), "linear part", 396, "stacked ranks", *ranks)


if __name__ == "__main__":
    check()
