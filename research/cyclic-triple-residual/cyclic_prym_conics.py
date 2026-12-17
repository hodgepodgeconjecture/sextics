"""Linear motions on conics in the Prym plane.

Python 3.10+, NumPy, SymPy and python-flint. Prepared with OpenAI Codex
assistance. Set OPENBLAS_NUM_THREADS=1 for predictable memory and timing.
"""

from functools import cache

import numpy as np
from flint import nmod_mat

from cyclic_prym_plane_covers import Z, a, plane, point, prime, reduce_mod, v, x, y


@cache
def mons(n, d):
    if n == 1:
        return [(d,)]
    return [(j, *tail) for j in range(d, -1, -1) for tail in mons(n-1, d-j)]


def inc(t, i):
    return t[:i]+(t[i]+1,)+t[i+1:]


def mod(A):
    return nmod_mat(np.asarray(A, dtype=np.int64).tolist(), prime)


def array(A):
    return np.array(A.tolist(), dtype=np.int64)


def mult(g, d):
    """Rows for multiplication by a homogeneous polynomial on ternary forms."""
    src = mons(3, d)
    out = mons(3, d+g.total_degree())
    M = np.zeros((len(src), len(out)), dtype=np.int64)
    for i, m in enumerate(src):
        for e, c in g.terms():
            M[i, out.index(tuple(b+c0 for b, c0 in zip(m, e, strict=True)))] = int(c)
    return M


def motion(t):
    """Rows for (dot U/y, dot W). Spatial velocity degree t+1."""
    out = []
    for f, scale in zip(plane(), (y, 1), strict=True):
        blocks = []
        for i, variable in enumerate((x, v, y, Z, a)):
            d = t+int(i < 3)
            if d >= 0:
                g = reduce_mod(f.diff(variable).subs(point)/scale, x, v, y)
                blocks.append(mult(g, d))
        out.append(np.vstack(blocks))
    return np.hstack(out)


def multiplication(F, t):
    A, B = mult(F, t+1), mult(F, t+4)
    return np.block([[A, np.zeros((len(A), B.shape[1]), dtype=np.int64)],
                     [np.zeros((len(B), A.shape[1]), dtype=np.int64), B]])


def pencil(t):
    """Six coefficient matrices of the linear pencil, with inputs in rows."""
    T = motion(t)
    N, n = mod(T).nullspace()
    assert n == T.shape[1]-T.shape[0]
    quotient = array(N)[:, :n]
    coeff = []
    for i, j, h in mons(3, 2):
        F = reduce_mod(x**i*v**j*y**h, x, v, y)
        coeff.append(multiplication(F, t) @ quotient % prime)
    if t == 0:
        return np.array(coeff)
    assert t == 1
    small = motion(-1)
    R, r = mod(small).rref()
    assert r == 3
    pivots = array(R).astype(bool).argmax(axis=1)
    assert all(not np.any(small @ mat % prime) for mat in coeff)
    return np.delete(np.array(coeff), pivots, axis=1)


def diagonal(M, d):
    """The degree-d contraction on just the first three conic coordinates."""
    fs = mons(3, d)
    out = mons(3, d-1)
    A = np.zeros((len(out), 27, len(fs), 18), dtype=np.int64)
    indices = {e: i for i, e in enumerate(fs)}
    for i, e in enumerate(out):
        for j in range(3):
            A[i, :, indices[inc(e, j)], :] = M[j].T
    return A.reshape(27*len(out), 18*len(fs))


def centered(A):
    # All entries are exact integers. Reduction to centered residues
    # keeps dot products far below 2**53, including on the last block.
    A -= np.rint(A*(1.0/prime))*prime
    return A


def pivots(A):
    R, r = mod(A).rref()
    return np.argmax(array(R)[:r] != 0, axis=1)


def final_rank(A):
    """Block elimination, leaving the last rank computation to FLINT."""
    n = len(A)
    assert A.shape == (4536, 4536)
    r = 0
    while r < n:
        end = min(n, r+640)
        rows = pivots(A[r:, r:end].T)+r
        if len(rows) < end-r:
            return r+mod(A[r:, r:]).rank()
        swap = rows[rows >= end]
        bad = sorted(set(range(r, end))-set(rows))
        if bad:
            A[bad], A[swap] = A[swap].copy(), A[bad].copy()
        inv = array(mod(A[r:end, r:end]).inv()).astype(float)
        B = centered(inv @ A[r:end, end:])
        A[end:, end:] -= A[end:, r:end] @ B
        centered(A[end:, end:])
        r = end
    return r


def macaulay(L):
    transform = np.array([
        [137, 582, 867, 821, 782, 64], [261, 120, 507, 779, 460, 483],
        [667, 388, 807, 214, 96, 499], [29, 914, 855, 399, 443, 622],
        [780, 785, 2, 712, 456, 272], [738, 821, 234, 605, 967, 104],
    ], dtype=np.int64)
    assert mod(transform).rank() == 6
    M = (transform @ L.reshape(6, -1) % prime).reshape(L.shape)
    assert np.finfo(float).nmant >= 52
    # At degree zero in the first group all inputs are free.
    rest = mons(3, 10)
    idx = {e: i for i, e in enumerate(rest)}
    used = 18*len(rest)
    E = np.eye(used, 4536).reshape(len(rest), 18, 4536)
    checks = []
    for d in range(1, 11):
        rest = mons(3, 10-d)
        A = diagonal(M, d)
        nr, nc = A.shape
        cols = pivots(A) if nc > nr else np.arange(nc)
        rows = pivots(A.T) if nr > nc else np.arange(nr)
        assert len(cols) == len(rows) == min(nr, nc)
        inv = array(mod(A[rows][:, cols]).inv()).astype(float)
        test = [i for i in range(nr) if i not in rows]
        free = [i for i in range(nc) if i not in cols]
        block = np.zeros((len(rest), nc, 4536))
        if test:
            rem = np.empty((len(rest), len(test), 4536))
            checks.append(rem.reshape(-1, 4536))
        for i, e in enumerate(rest):
            # The other three coordinates only couple to the previous degree.
            rhs = 0
            for j in range(3):
                prev = E[idx[inc(e, j)]].reshape(nr//27, 18, 4536)
                rhs = rhs-M[3+j].T.astype(float) @ prev
            rhs = rhs.reshape(nr, 4536)
            if free:
                stop = used+len(free)
                block[i, free, np.arange(used, stop)] = 1.
                rhs[:, used:stop] -= A[:, free]
                used = stop
            block[i, cols, :] = centered(inv @ rhs[rows, :])
            if test:
                rem[i] = centered(A[test, :].astype(float) @ block[i]-rhs[test, :])
        E = block
        idx = {e: i for i, e in enumerate(rest)}
    assert used == 4536
    rank = final_rank(np.vstack(checks))
    print("Degree ten, reduced matrix size 4536, rank", rank)
    assert rank == 4526


if __name__ == "__main__":
    L = pencil(0)
    assert L.shape == (6, 18, 27) and pencil(1).shape == (6, 24, 27)
    print("Ordinary and twisted pencils constructed")
    macaulay(L)
