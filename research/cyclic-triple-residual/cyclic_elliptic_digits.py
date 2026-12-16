"""Check the two integral neighborhoods in cyclic-elliptic-digits.md.

No cache or solutions of intermediate lifting equations are inputs.
Run with assertions enabled. The grid computation uses Python integers
in the original sextic, int64 for small matrices and SymPy over F_5.
"""
from math import factorial, prod

import numpy as np
import sympy as sp

from cyclic_elliptic_branch import POINTS, check_rows, error, jacobian, surface


def split(matrix):
    """Row-reduce [Jacobian | identity], keeping the row operations."""
    h, w = matrix.shape
    mat = np.column_stack([matrix, np.eye(h, dtype=np.int64)]) % 5
    piv = []
    for j in range(w):
        i = len(piv)
        nz = np.flatnonzero(mat[i:, j])
        if not len(nz):
            continue
        k = i+nz[0]
        mat[[i, k]] = mat[[k, i]]
        mat[i] = mat[i]*pow(int(mat[i, j]), -1, 5) % 5
        c = mat[:, j].copy()
        c[i] = 0
        mat = (mat-c[:, None]*mat[i]) % 5
        piv.append(j)
    n = len(piv)
    free = [i for i in range(w) if i not in piv]
    I = np.zeros((w, h), dtype=np.int64)
    I[piv] = mat[:n, w:]
    assert n == 30 and np.array_equal(I[piv]@matrix[:, piv] % 5, np.eye(n))
    assert not (mat[n:, w:]@matrix % 5).any()
    return I, mat[n:, w:], free


def monomials(d, n):
    if n == 1:
        yield (d,)
    else:
        for i in range(d+1):
            for tail in monomials(d-i, n-1):
                yield (i,)+tail


GRID = [m for d in range(7) for m in monomials(d, 6)]
INDEX = {m: j for j, m in enumerate(GRID)}
X = sp.symbols("x:6")
MON = [prod(x**e for x, e in zip(X, m)) for m in GRID]


def interpolate(values):
    """Recover the power coefficients mod 5^7, using values mod 5^8."""
    D = values.copy()
    for k in range(6):
        for level in range(1, 7):
            for i in reversed(range(len(GRID))):
                v = list(GRID[i])
                if v[k] >= level:
                    v[k] -= 1
                    D[i] = (D[i]-D[INDEX[tuple(v)]]) % 5**8
    for i, m in enumerate(GRID):
        f = prod(factorial(t) for t in m)
        if f % 5 == 0:
            assert not (D[i] % 5).any()
            D[i] //= 5
            f //= 5
        D[i] = D[i]*pow(f, -1, 5**7) % 5**7
    # Convert products of falling factorials to ordinary monomials.
    for k in range(6):
        for level in range(5, 0, -1):
            for i, m in enumerate(GRID):
                if m[k] > level:
                    v = list(m)
                    v[k] -= 1
                    D[INDEX[tuple(v)]] -= level*D[i]
        D %= 5**7
    return D.T


def residual(point):
    params, frame, _ = point
    params = np.array(params, dtype=int)
    rows = np.array(frame, dtype=int) % 5
    ys = surface(params)
    check_rows(rows, params, ys)
    _, h1, h2, h3 = map(int, params[-4:])
    assert h3*(3*h1*h3-h2*h2) % 5 and rows[4, 5]
    base = np.array([int(a) for a in np.r_[rows.flatten(), params[-4:]]], dtype=object)
    assert not error(base, ys, 5).any()
    I, C, free = split(jacobian(base, ys, 5))
    fixed = [29, 37, 38, 39]
    idx = [i for i in free if i not in fixed]
    assert idx == [22, (23 if params[0] == 2 else 25), 26, 27, 28, 36]

    def evaluate(z):
        w = base.copy()
        for i, a in zip(idx, z):
            w[i] += 5*a
        for j in range(1, 8):
            m = 5**j
            rhs = I @ np.asarray(error(w, ys, 5*m), dtype=np.int64)
            assert not (rhs % m).any()
            w -= (m*(rhs//m % 5)).astype(object)
        r = np.asarray(error(w, ys, 5**8), dtype=np.int64)
        assert not (I@r % 5**8).any()
        return C@r % 5**8

    assert len(GRID) == 924
    coeff = interpolate(np.array([evaluate(z) for z in GRID]))
    assert not (coeff % 625).any()
    assert not coeff[:, [sum(m) > 4 for m in GRID]].any()
    for z in [(2, -1, 0, 3, 5, 2), (1, 4, 2, 1, -2, 1)]:
        values = np.array([prod(t**e for t, e in zip(z, m)) for m in GRID])
        assert not ((coeff@values-evaluate(z)) % 5**7).any()
    return coeff//625


def consequences(P, digits):
    """Keep unit pivot rows and divide all dependent rows by five."""
    M = P.copy()
    ranks = []
    for level in range(digits):
        n = 5**(digits-level)
        r = 0
        for j in reversed(range(M.shape[1])):
            nz = np.flatnonzero(M[r:, j] % 5)
            if not len(nz):
                continue
            k = nz[0]+r
            M[[r, k]] = M[[k, r]]
            M[r] = M[r]*pow(int(M[r, j]), -1, n) % n
            nz = np.flatnonzero(M[r+1:, j])+r+1
            M[nz] = (M[nz]-M[nz, j, None]*M[r]) % n
            r += 1
        ranks.append(r)
        assert not (M[r:] % 5).any()
        if level+1 < digits:
            M[r:] //= 5
            M %= n//5
    equations = [sum(int(row[j])*MON[j] for j in np.flatnonzero(row))
                 for row in M[:r]]
    G = sp.groebner(equations, *X, order="grevlex", modulus=5)
    return ranks, [g.as_expr() for g in G.polys]


def substitute(P, forms):
    keep = np.flatnonzero(P.any(axis=0))
    change = np.zeros((len(keep), len(GRID)), dtype=np.int64)
    for k, i in enumerate(keep):
        f = sp.Poly(prod(t**e for t, e in zip(forms, GRID[i])), *X)
        for m, c in f.terms():
            change[k, INDEX[m]] = int(c) % 125
    return P[:, keep]@change % 125


def test(point):
    m = point[0][0]
    P = residual(point)
    ranks, linear = consequences(P, 3)
    u, v = X[4:]
    forms = {2: [u-1, -u+2*v-2, -u+2*v+1, -2*u-2*v+2],
             3: [-u-1, -u+v, -2*u+2*v+1, -2]}[m]
    assert ranks == [3, 9, 16-m] and linear == [x-f for x, f in zip(X, forms)]
    print("m =", m, "first ranks", ranks, "basis", linear)
    Q = substitute(P, [5*x+f for x, f in zip(X, forms)]+[u, v])
    assert not (Q % 5).any()
    ranks, final = consequences(Q//5, 2)
    assert ranks == [3, 9] and final == [1]
    print("Second ranks", ranks, "basis", final, "no solution modulo", 5**8)


if __name__ == "__main__":
    for point in POINTS:
        test(point)
