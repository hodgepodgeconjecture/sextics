"""Local tests for the four free determinant coordinates.

Python 3.10+, NumPy and python-flint 0.9. Peak memory under a few GB.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations, product

import numpy as np
from flint import nmod_mat

from cyclic_prym_determinant_pair import (
    COEFF, PAIRS, differential, directions, forms, gradient, inputs,
    linear, star, variation,
)


def arr(A):
    return np.array(A.tolist(), dtype=np.int64)


def mat(A, p):
    return nmod_mat((A % p).tolist(), p)


def null(A, p):
    N, n = mat(A, p).nullspace()
    return arr(N)[:, :n]


def pivots(A, p):
    rows, r = mat(A, p).rref()
    return arr(rows)[:r].astype(bool).argmax(axis=1)


def split(A, p):
    """Inverse on a full minor with zeros elsewhere, and cokernel rows."""
    I = pivots(A, p)
    J = pivots(A[:, I].T, p)
    m, n = A.shape
    X = np.zeros((n, m), dtype=np.int64)
    X[np.ix_(I, J)] = arr(mat(A[np.ix_(J, I)], p).inv())
    R = np.eye(m, dtype=np.int64)-A @ X
    return X, R[[j for j in range(m) if j not in J]] % p


def model(p, e):
    M = forms(inputs(0), COEFF)
    v = directions(p, M)
    J0 = arr(differential(p, gradient(M), 0))
    freeze = [next(j for j, (i, _) in enumerate(inputs(0)) if i == h)
              for h in (0, 1, 2, 3, 9, 11)]
    J0[:, freeze] = 0
    X0, L0 = split(J0, p)
    assert L0.size == 0
    T = np.array([[int(w[j].get(m, 0)) for j, m in inputs(0)] for w in v])
    assert not (J0 @ T.T % p).any()
    changes = [variation(M, w) for w in v]
    A = np.stack([arr(differential(p, w, 0)) for w in changes])
    acceleration = -X0 @ (A @ T.T % p) % p

    J = arr(differential(p, gradient(M), e))
    X, L = split(J, p)
    assert L.shape[0] == 7 and mat(J, p).rank() == J.shape[1]
    dJ = np.stack([arr(differential(p, w, e)) for w in changes])
    H = L @ dJ % p
    cols = pivots(H.reshape(28, -1), p)
    H = H[:, :, cols]
    assert H.shape == (4, 7, 15 if e == 1 else 8)
    if e == 2:
        return H
    dn = -X @ dJ[:, :, cols] % p
    Q = np.zeros((4, 4, 7, 15), dtype=np.int64)
    for i, j in product(range(4), repeat=2):
        star2 = star(v[i], v[j])
        dd = [star2[3*b+a] for a, b in PAIRS]+[{} for _ in range(4)]
        acc = forms(inputs(0), acceleration[i, :, j])
        total = [linear((1, x), (1, y)) for x, y in zip(dd, variation(M, acc))]
        Z = arr(differential(p, total, e))[:, cols]
        Q[i, j] = L @ ((Z+dJ[i] @ dn[j]+dJ[j] @ dn[i]) % p) % p
    assert (Q == Q.swapaxes(0, 1)).all()
    return H, Q


def cubics(H, N, p):
    """Evaluate all 3-minors on the columns of N."""
    B = H @ N % p
    return np.stack([
        sum(B[i, x]*(B[j, y]*B[k, z]-B[j, z]*B[k, y])
            for x, y, z in [(r, s, t), (s, t, r), (t, r, s)]) % p
        for i, j, k in combinations(range(4), 3)
        for r, s, t in combinations(range(7), 3)
    ], axis=1)


def septics(H, p):
    """Annihilator equations for a possible rank-one matrix."""
    rng = np.random.default_rng(30916)
    A = null(H.reshape(28, 15).T, p)
    assert A.shape == (28, 13)
    A = (A @ rng.integers(0, p, (13, 13)) % p).T.reshape(13, 4, 7)
    Z = rng.integers(0, p, (128, 4))
    B = np.einsum("qa,iaj->qij", Z, A) % p
    subsets = rng.permutation(list(combinations(range(13), 7)))[:160]
    ranks = nmod_mat([[int(mat(M[S], p).det()) for S in subsets] for M in B], p)
    assert ranks.rank() == 120


def product_rank(A, B, p):
    # Gram matrix of the row-wise tensor products.
    G = (A @ A.T % p)*(B @ B.T % p) % p
    return nmod_mat(*G.shape, G.ravel().tolist(), p).rank()


def slice_ranks(H, p):
    rng = np.random.default_rng(1122)
    section = rng.integers(0, p, (15, 10))
    N = rng.integers(0, p, (10, 2030))
    C = cubics(H @ section % p, N, p)
    assert mat(C, p).rank() == 140
    assert product_rank(C, N.T, p) == 665
    i, j = np.triu_indices(10)
    assert product_rank(C, (N[i]*N[j] % p).T, p) == 2002


def wedge(X, Y, p):
    return (X[:, :, None]*Y[:, None, :]-X[:, None, :]*Y[:, :, None]) % p


def restricted_rank(H, Q, p):
    n = 4216
    rng = np.random.default_rng(3702)
    T = rng.integers(0, p, (n, 2, 4))
    T[:, :, :2] = np.eye(2, dtype=np.int64)
    lines = [null((t @ H.reshape(4, -1) % p).reshape(14, -1), p) for t in T]
    assert all(v.shape == (15, 1) for v in lines)
    N = np.array([v[:, 0] for v in lines])
    B = (H @ N.T % p).transpose(2, 0, 1)
    assert not (T @ B % p).any()
    w = wedge(B[:, 2], B[:, 3], p)
    t = wedge(T[:, 0], T[:, 1], p)
    assert (t[:, 0, 1] == 1).all()
    q = (Q @ N.T % p).transpose(3, 0, 1, 2)
    D = np.einsum("pia,pjb,pabk->pijk", t, t, q) % p
    a, b = np.triu_indices(4)
    D = D[:, a, b]
    i, j, k = np.array(list(combinations(range(7), 3))).T
    F = (D[:, :, i]*w[:, None, j, k]+D[:, :, j]*w[:, None, k, i]
         +D[:, :, k]*w[:, None, i, j]) % p
    u, v = np.triu_indices(7, 1)
    return product_rank(F.reshape(n, -1), w[:, u, v], p)


def run(p):
    H2 = model(p, 2)
    N = np.random.default_rng(392).integers(0, p, (8, 140))
    assert mat(cubics(H2, N, p), p).rank() == 120
    H, Q = model(p, 1)
    septics(H, p)
    slice_ranks(H, p)
    print(p, "cubic and septic ranks 120 and 120, slice ranks 140 665 2002", flush=True)
    r = restricted_rank(H, Q, p)
    assert r == 4201
    print(p, "restricted quintic rank", r, flush=True)


if __name__ == "__main__":
    run(1009)
    run(1013)
