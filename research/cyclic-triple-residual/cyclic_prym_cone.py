"""Motion through one transverse order on a single surface.

All calculations are in prime fields, including truncated series.
Python 3.10+, python-flint 0.9 and NumPy. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement

import numpy as np
from flint import nmod_mat

from cyclic_prym_determinant_pair import outputs


# a, r, s, the three coefficients of P and the two of each of l and m.
# The other two rows are A and B in increasing y-degree.
SEEDS = {
    37: ([22, 19, 12, 0, 13, 16, 15, 14, 2, 11], [1, 9, 22, 31], [1, 28, 22, 6]),
    61: ([39, 13, 27, 10, 57, 8, 9, 25, 0, 56], [1, 0, 0, 11], [1, 0, 0, 50])
}


def normal_columns(e):
    # Exponents of v,V,W,x,y after dropping T^e.
    return [(v, (u+2*w)//3, (2*u+w)//3, x, y)
            for u, v, t, x, y, w in outputs(e) if t == e and v < 5]


FIRST = normal_columns(1)
SECOND = normal_columns(2)
LEFT, RIGHT = np.array(list(combinations_with_replacement(range(len(FIRST)), 2))).T


def mat(values, p):
    return nmod_mat((values % p).tolist(), p)


def inv(values, p):
    return np.array(mat(values, p).inv().tolist(), dtype=np.int64)


def prod(f, g, p):
    """Truncated in the first index, pointwise in all the other indices."""
    h = np.zeros(np.broadcast_shapes(f.shape, g.shape), dtype=np.int64)
    n = len(h)
    for i in range(n):
        h[i:] += f[i]*g[:n-i]
    return h % p


def value(c, y):
    return sum(t*y**i for i, t in enumerate(c))


def central(solutions, A, B, k, p):
    # Each column gives an arc. Evaluate binary forms at 1,y.
    a, r, s, p0, p1, p2, l0, l1, m0, m1 = solutions.transpose(2, 0, 1)
    inv4 = pow(4, -1, p)

    def mul(f, g):
        return prod(f, g, p)

    c4, c2 = [], []
    for y in range(5):
        W, P = (r+s*y) % p, (p0+p1*y+p2*y*y) % p
        l, m = (l0+l1*y) % p, (m0+m1*y) % p
        R = mul(a, W)
        U = mul(R, W)
        L = (U+y*R) % p
        L[0] = (L[0]+y) % p
        C4 = mul(mul(R, R), mul(a, a))
        C2 = (mul(U, U)+k*(y*U+y*mul(R, R)+y**3*R)-k*k*inv4*mul(L, L)) % p
        if y < 3:
            c4.append(2*P+mul(l, m)-C4)
        c2.append(mul(P, P)+value(A, y)*m+value(B, y)*l-C2)
    return np.stack(c4+c2, axis=2) % p


def arcs(p, order):
    c, A, B = SEEDS[p]
    assert list(np.convolve(A, B) % p) == [1, 0, 0, 0, 0, 0, 1]
    k = 5*pow(7, -1, p) % p
    j = np.stack((np.tile(c, (10, 1)), np.eye(10, dtype=np.int64)))
    test = central(j, A, B, k, p)
    assert not test[0].any()
    J = test[1].T
    C = inv(J[:, :8], p)
    tangent = np.vstack((-C @ J[:, 8:] % p, np.eye(2, dtype=np.int64)))
    assert not (J @ tangent % p).any()
    series = np.zeros((order+1, order+1, 10), dtype=np.int64)
    series[0] = c
    series[1, :, 8] = 1
    series[1, :, 9] = np.arange(order+1)
    for i in range(1, order+1):
        errors = central(series[:i+1], A, B, k, p)
        series[i, :, :8] = -errors[i] @ C.T % p
    assert not central(series, A, B, k, p).any()
    return series, tangent


def solve(J, Y, p):
    """Solve J X = Y in truncated matrix series in each direction."""
    Z = inv(J[0, 0], p)
    assert (J[0] == J[0, 0]).all()
    X = np.zeros_like(Y)
    for i in range(len(Y)):
        U = Y[i].copy()
        for j in range(1, i+1):
            U -= J[j] @ X[i-j]
        X[i] = Z @ (U % p) % p
    return X


def obstructions(series, p):
    _, A, B = SEEDS[p]
    k = 5*pow(7, -1, p) % p
    a, r, s, p0, p1, p2, l0, l1, m0, m1 = series.transpose(2, 0, 1)
    zero = np.zeros_like(a)
    one = zero.copy()
    one[0] = 1

    def mul(f, g):
        return prod(f, g, p)

    aa = mul(a, a)
    powers = [one, a, aa, mul(a, aa)]
    J, dh, h, g, e = [], [], [], [], []
    for degree, count in ((2, 3), (4, 5)):
        for y in range(count):
            W, P = (r+s*y) % p, (p0+p1*y+p2*y*y) % p
            l, m = (l0+l1*y) % p, (m0+m1*y) % p
            WW = mul(W, W)
            if degree == 2:
                dC = 4*mul(powers[3], WW)
                eC = 6*mul(aa, WW)
                Q, U, V = 2*one, m, l
            else:
                ds = (WW+y*W) % p
                eC = (mul(WW, WW)+k*y*WW-k*k*pow(4, -1, p)*mul(ds, ds)) % p
                dC = 2*mul(a, eC)+k*(y*WW+y**3*W)-k*k*pow(2, -1, p)*y*ds
                Q, U, V = 2*P, value(B, y)*one, value(A, y)*one
            J.append(np.stack([-dC, Q, Q*y, Q*y*y, U, U*y, V, V*y], axis=2))
            e.append(eC)
            wp = [one, W, WW]

            def restrict(columns, derivative=False):
                terms = []
                for v, b, j, x0, y0 in columns:
                    if j+x0+y0 == 0:
                        assert v == 4 and not derivative
                        terms.append(-P if degree == 2 else zero)
                    elif j+x0+y0 != degree or (derivative and not b):
                        terms.append(zero)
                    else:
                        f = mul(powers[b-int(derivative)], wp[j])
                        terms.append((b if derivative else 1)*y**y0*f)
                return np.stack(terms, axis=2)

            h.append(restrict(FIRST))
            dh.append(restrict(FIRST, True))
            g.append(restrict(SECOND))
    J = np.stack(J, axis=2) % p
    X = solve(J, np.stack(h, axis=2) % p, p)
    b = X[:, :, 0]

    def mixed(v, w):
        return mul(v[:, :, LEFT], w[:, :, RIGHT])+mul(w[:, :, LEFT], v[:, :, RIGHT])

    bb = mixed(b, b)
    residual = []
    for i, (f, d) in enumerate(zip(e, dh)):
        y = i if i < 3 else i-3
        C = mul(f[:, :, None] % p, bb)+mixed(d % p, b)
        if i < 3:
            l1 = (X[:, :, 4]+X[:, :, 5]*y) % p
            m1 = (X[:, :, 6]+X[:, :, 7]*y) % p
            C -= mixed(l1, m1)
        else:
            Q = (X[:, :, 1]+X[:, :, 2]*y+X[:, :, 3]*y*y) % p
            C -= mixed(Q, Q)
        C[:, :, LEFT == RIGHT] *= pow(2, -1, p)
        residual.append(np.concatenate((C, g[i]), axis=2))
    # The final four columns of J are the four free second corrections.
    R = solve(J, np.stack(residual, axis=2) % p, p)
    return R[:, :, :4, :]


def run(p):
    order = 11
    assert (len(FIRST), len(SECOND)) == (22, 15)
    series, _ = arcs(p, order)
    R = obstructions(series, p)
    ranks = []
    for j in [0, 1, 5, 10, order]:
        M = mat(R[:j+1].reshape(-1, 268), p)
        ranks.append(M.rank())
    assert ranks == [4, 12, 84, 264, 267]
    assert mat(R[:3, :, :, -15:].reshape(-1, 15), p).rank() == 15
    v = np.zeros(268, dtype=np.int64)
    for i, j, coefficient in [(1, 3, -1), (2, 2, 2)]:
        x, y = [FIRST.index((3-a, a, 2, 0, 0)) for a in (i, j)]
        v[np.flatnonzero((LEFT == x) & (RIGHT == y)).item()] = coefficient
    assert not (R @ v % p).any()
    print(p, "central and transverse ranks 8 and 8, second ranks", ranks,
          "quadratic correction rank 15")


if __name__ == "__main__":
    for prime in SEEDS:
        run(prime)
