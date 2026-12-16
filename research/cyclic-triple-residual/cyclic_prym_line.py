"""Exact Taylor coefficients for the original one-parameter pencil.

Use Fermat symbols and integer-scaled Taylor rows. Only the final rank
tests need a finite field. Prepared with OpenAI Codex assistance.
"""
from collections import Counter
from itertools import product
from math import comb, gcd, prod

import numpy as np
import sympy as sp

from cyclic_five_direction_growth import rank
from small_denominator_bound import add, polynomial, source, weight


def multiply(P, Q):
    out = Counter()
    for m, b in P.items():
        for n, c in Q.items():
            out[tuple(i+j for i, j in zip(m, n))] += b*c
    return out


def models():
    # Start from 7 times the protected polynomial.
    diagonal = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    S = {a: 1 for a in polynomial if max(a) < 6}
    assert polynomial == {**diagonal, **{a: 5 for a in S}}
    assert len(S) == 6 and all(weight(a) == (0, 0, 0) for a in S)
    assert source == (3, 0, 0, 3, 0, 0)
    box = [a for a in product(range(5), repeat=6) if weight(a) == weight(source)]
    X = [[a for a in box if sum(a) == 6*j] for j in (1, 2, 3)]
    assert [len(v) for v in X] == [41, 119, 26] and source in X[0]

    # In the auxiliary family R^3 remains fixed. Omit its exponent.
    def take(q):
        return Counter({a[:2]+a[3:]: c for a, c in S.items() if a[2] == q})

    L, M = take(3), take(0)
    assert len(L) == len(M) == 3
    B = M + multiply(L, L)

    def score(m):
        return sum(i*j for i, j in zip(m, (2, 0, 3, 3, 1))) % 6

    assert all(sum(m) == 6 and score(m) == 0 for m in B)
    W = [[m for m in product(range(5), repeat=5)
          if sum(m) == n and score(m) == 3] for n in (3, 9, 15)]
    assert [len(v) for v in W] == [8, 64, 23]
    assert {m[:2]+m[3:] for m in X[0] if m[2] == 3} == set(W[0])
    N = [m[:2]+m[3:] for m in X[0] if m[2] == 0]
    mul = sp.Matrix([[L[tuple(b-a for b, a in zip(y, x))] for x in N] for y in W[1]])
    assert mul.shape == (64, 33)
    kernel = mul.nullspace()
    assert len(kernel) == 1
    assert {m: z for m, z in zip(N, kernel[0]) if z} == {
        (3, 0, 0, 3, 0): 1, (0, 1, 1, 4, 0): -1, (1, 0, 0, 4, 1): -1}
    print("Auxiliary leading multiplication rank 32 and kernel checked over Q")
    return (X, S), (W, B)


def taylor_rows(model, order):
    basis, velocity = model
    ends = basis[0]
    index = {m: i for i, m in enumerate(sum(basis, []))}
    m = len(ends)
    # A_j and lower blocks store 6^j times the j-th derivative for F_0-tB.
    A, D = [], []
    term = {(0,)*len(ends[0]): 1}
    for j in range(1, order+1):
        term = multiply(term, velocity)
        P = np.zeros((m, len(index)), dtype=object)
        for i, e in enumerate(ends):
            for v, c in term.items():
                powers = add(e, v)
                rem = tuple(b % 6 for b in powers)
                if 5 in rem:
                    continue
                q = sum(b//6 for b in powers)
                assert q <= j
                scale = prod(prod(range(b+1, a, 6)) for a, b in zip(powers, rem))
                P[i, index[rem]] += c * 6**(j-q) * scale
        # Left-normalize the first block to the identity as a series.
        row = P[:, m:].copy()
        for k in range(1, j):
            row -= comb(j, k) * (A[k-1] @ D[j-k-1])
        A.append(P[:, :m])
        D.append(row)
    return D


def full_order(matrix, prime):
    """Sparse elimination by rows in the banded square, stopping on rank loss."""
    size = len(matrix)
    assert matrix.shape == (size, size)
    A = matrix % prime
    for j in range(size):
        nonzero = np.flatnonzero(A[j:, j])+j
        if not len(nonzero):
            return j
        i = nonzero[0]
        if i != j:
            A[[j, i]] = A[[i, j]]
        stop = np.flatnonzero(A[j])[-1]+1
        pivot = A[j, j:stop] * pow(int(A[j, j]), -1, prime) % prime
        rows = nonzero[1:]
        A[rows, j:stop] = (A[rows, j:stop]-A[rows, j, None]*pivot) % prime
    return size


def ranks(name, model, order, prime, rows):
    m, b, n = map(len, model[0])
    assert gcd(m, n) == 1
    data = [np.asarray(row % prime, dtype=np.int64) for row in rows]
    assert all(row.shape == (m, b+n) for row in data)
    middle = [rank(np.vstack(data[:i])[:, :b], prime) for i in range(1, order+1)]
    assert middle == ([40, 79, 118, 119] if name == "X" else list(range(8, 65, 8)))
    assert not np.any(data[0][:, b:])
    offsets = (4, 0, 15) if name == "X" else (-7, 0, -3, -6, -9, -12, -15)
    assert len(offsets) == order-1
    matrix = sum(np.kron(np.eye(n, m, k=h, dtype=np.int64), row[:, b:])
                 for row, h in zip(data[1:], offsets))
    assert matrix.shape == (m*n, m*n)
    end = full_order(matrix, prime)
    assert end == m*n
    print(name, "modulo", prime, "stacked middle", middle, "end rank", end)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    for name, model, order in zip(("X", "W"), models(), (4, 8)):
        rows = taylor_rows(model, order)
        for prime in (101, 109):
            ranks(name, model, order, prime, rows)
