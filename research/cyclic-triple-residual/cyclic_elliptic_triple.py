"""Exact smooth elliptic normal sextics from a triple-root plane at five.

See cyclic-elliptic-triple.md. All full-precision computations use Python
integers. A pair (a,b) denotes a+b*w with w^2=2. Residues are coded by
a+5*b with a,b in 0..4. The pair index is the leading array index.
"""
from functools import lru_cache
from itertools import permutations

import numpy as np
import sympy as sp

from cyclic_elliptic_drop import solve
from small_denominator_bound import polynomial, source


def prod(x, y):
    a, b = x
    c, d = y
    return np.array([a*c+2*b*d, a*d+b*c], dtype=object)


def unit(i):
    return np.array([i, 0], object)


def inv(x, m):
    a, b = map(int, x)
    return np.array([a, -b], object)*pow(a*a-2*b*b, -1, m) % m


def entry(code):
    return np.array([code % 5, code//5], object)


def codes(x):
    return np.array(x[0] % 5+5*(x[1] % 5), int)


# Parameters p = (beta,h0,lambda,36 row corrections,5 quartic corrections).
weights = np.ones(41, int)
weights[[0, 4]] = 3
weights[[1, 5, 6, 10, 18, 22]] = 2
weights[30:36] = [11, 10, 9, 8, 11, 10]
powers = 5**np.maximum(1, 11-np.r_[0:19, 0:17])


def pack(p, m):
    t, a, A = p[:, :3].T
    t2 = prod(t, t) % m
    t3 = prod(t2, t) % m
    t4 = prod(t2, t2) % m
    b = prod(-A-t, inv(prod(t4, t), m)) % m
    c = prod(2*(unit(1)-prod(t4, b)), inv(t3, m)) % m
    d = (-2*prod(t, c)-prod(t2, b)) % m
    e = (-2*prod(t, d)-prod(t2, c)) % m
    b1 = 4*(a+unit(1))
    b2 = 3*(3*(b+2*prod(t, a)+unit(12))+unit(13))
    b3 = 3*(3*(c+2*prod(t, b)+prod(t2, a)+unit(4))+unit(6))
    flat = p[:, 3:]*5**weights
    for i, v in [(3, 1), (8, 1), (12, 3), (13, 2), (16, 1), (17, t),
                 (20, A), (25, b1), (26, b2), (27, b3),
                 (36, a), (37, b), (38, c), (39, d), (40, e)]:
        flat[:, i] += unit(v) if isinstance(v, int) else v
    return (flat[:, :36] % m).reshape(2, 6, 6), flat[:, 36:] % m


@lru_cache(None)
def constants(m):
    j = K = 2
    while (j*j+1) % m:
        j = (j-(j*j+1)*pow(2*j, -1, m)) % m
    while (7*K**6+5*K**3+7) % m:
        K = (K-(7*K**6+5*K**3+7)*pow(42*K**5+15*K**2, -1, m)) % m
    return j, K


def raw(z, h, m):
    """Return the 36 coefficients of 7F after substitution, before division."""
    u, q, v, A, B, C = z.transpose(1, 0, 2)
    j, K = constants(m)
    rows = np.array([u, v, K*(u+5*A), j*(v+5*C), q, j*(q+5*B)]) % m
    coef = np.zeros((2, 19, 7), object)
    basis = [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1)]
    for exps, k in polynomial.items():
        term = np.zeros((2, 1, 1), object)
        term[0, 0, 0] = int(k)
        for row, n in zip(rows, exps):
            for _ in range(n):
                size, deg = term.shape[1:]
                out = np.zeros((2, size+3, deg+1), object)
                for (a, b), (r, s) in zip(row.T, basis):
                    if a:
                        out[:, r:r+size, s:s+deg] += term*a
                    if b:
                        out[0, r:r+size, s:s+deg] += term[1]*(2*b)
                        out[1, r:r+size, s:s+deg] += term[0]*b
                term = out % m
        coef += term
    for i in range(6, 1, -1):
        for k, t in enumerate(h.T):
            coef[:, k:, i-2] += prod(t, coef[:, :19-k, i] % m)
    assert not np.any(coef[:, 17:, 1] % m)
    return np.hstack([coef[:, :, 0], coef[:, :17, 1]]) % m


def cut(p, m):
    """Coefficient of x^i or x^i Y divided by 5^(1+max(1,11-i))."""
    mod = m*5**12
    y = raw(*pack(p, mod), mod)
    assert not (y % (5*powers)).any()
    return y//(5*powers) % m


def jac(p):
    t = cut(p, 25)
    v = p.copy()
    cols = []
    for i in range(44):
        v[0, i] += 5
        col = (cut(v, 25)-t) % 25
        assert not np.any(col % 5)
        cols.append(col//5)
        v[0, i] -= 5
    return np.stack(cols, axis=-1).astype(int)


def linear(M, rhs=None):
    """Rank and one solution over F_25 by restriction of scalars to F_5."""
    X, Y = M
    J = np.block([[X, Y*2], [Y, X]])
    rank, k = solve(J, None if rhs is None else np.array(rhs, int).reshape(-1))
    assert rank % 2 == 0
    return rank//2, None if k is None else k.reshape(2, -1).astype(object)


def smooth(h):
    assert codes(h[:, 4])
    syl = np.zeros((2, 7, 7), int)
    g = np.array(h, int)[:, 1:]*np.arange(1, 5)
    for i in range(3):
        syl[:, i:i+5, i] = h
    for i in range(4):
        syl[:, i:i+4, i+3] = g
    assert linear(syl)[0] == 7


def seed(beta):
    # The nonsplit h0=14, lambda=22 solution of the local equations.
    # Specify u2, the two entries of q1,A1,B0,u1,q0,A0,u0, respectively.
    lead = [2, 7, 11, 19, 23, 24, 28, 1, 5, 6, 10, 18, 22, 0, 4]
    jets = [0, 21, 23, 7, 3, 15, 7, 23, 19, 5, 7, 11, 19, 8, 3]
    p = np.zeros((2, 44), object)
    p[:, :3] = np.array(list(map(entry, (beta, 14, 22)))).T
    p[:, np.array(lead)+3] = np.array(list(map(entry, jets))).T
    ids = [3+i for i in range(41) if i not in lead]
    err = cut(p, 5)
    cols = []
    for i in ids:
        p[0, i] += 1
        cols.append((cut(p, 5)-err) % 5)
        p[0, i] -= 1
    r, k = linear(np.stack(cols, axis=-1).astype(int), -err)
    assert r == 19 and k is not None
    p[:, ids] = k
    assert not cut(p, 5).any()
    smooth(pack(p, 5)[1])
    return p


def frame(p):
    z, _ = pack(p, 5**13)
    d = unit(0)
    for a in permutations(range(6)):
        val = unit(1)
        for i, j in enumerate(a):
            sign = (-1)**sum(k > j for k in a[:i])
            val = sign*prod(val, z[:, i, j])
        d += val
    assert not (d % 5**12).any() and codes(d//5**12) == 21


def norm_check(p, ids):
    # Central difference of step 5 gives the derivative modulo 25.
    columns = []
    for i in ids:
        v = np.zeros_like(p)
        v[0, i] = 5
        diff = (cut(p+v, 125)-cut(p-v, 125)) % 125
        assert not np.any(diff % 5)
        columns.append((diff//5)*13 % 25)
    X, Y = np.stack(columns, axis=-1).astype(int)
    norm = sp.Matrix(np.block([[X, 2*Y], [Y, X]])).det(method="domain-ge")
    assert norm % 25 == 0 and norm % 125
    return norm % 125


def exact(beta):
    p = seed(beta)
    J = jac(p)
    for j, k, rank in [(5, 3, 26), (4, 2, 28), (3, 1, 30), (0, 0, 35)]:
        rows = np.r_[j:19, 19+j:36]
        assert linear(J[:, rows, k:])[0] == rank

    # 35 unit pivots. Take beta for the last variable.
    ids = np.array([*range(1, 29), *range(31, 37), 38])
    block = J[:, :, ids]
    rank, k = linear(block, -(cut(p, 25)//5))
    assert rank == 35 and k is not None
    p[:, ids] += 5*k
    assert not cut(p, 25).any()
    v = np.zeros_like(p)
    v[0, 0] = 1
    v[:, ids] = linear(block, -J[:, :, 0])[1]
    delta = (cut(p+5*v, 125)-cut(p, 125)) % 125
    assert not (delta % 25).any()
    augmented = np.concatenate([block, (delta//25)[:, :, None]], axis=2)
    assert linear(augmented)[0] == 36

    # Generate a center. The independent residual, norm and frame checks
    # below suffice for Hensel regardless of how this center was found.
    for i in range(2, 6):
        err = cut(p, 5**(i+1))
        assert not (err % 5**i).any()
        _, k = linear(augmented, -(err//5**i))
        p += 5**(i-1)*prod(k[:, -1], v)
        err = cut(p, 5**(i+1))
        assert not (err % 5**i).any()
        _, k = linear(block, -(err//5**i))
        assert k is not None
        p[:, ids] += 5**i*k
    assert not cut(p, 5**6).any()
    assert not raw(*pack(p, 5**8), 5**8).any()
    norm = norm_check(p, [0, *ids])
    frame(p)
    print("beta", beta, "ranks 26,28,30,35. Norm mod 125", norm,
          "frame determinant valuation 12.")
    return p


if __name__ == "__main__":
    assert source == (3, 0, 0, 3, 0, 0)
    for beta in (5, 23):
        exact(beta)
