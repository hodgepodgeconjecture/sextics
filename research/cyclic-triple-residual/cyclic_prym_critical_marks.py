"""Critical marks on the protected threefold and closedness of their weights.

Python 3.10+, python-flint 0.9, NumPy. Prepared with OpenAI Codex assistance.
"""

import itertools as it

import numpy as np
from flint import nmod_mat, nmod_poly

p = 19


def inv(x):
    return pow(int(x), -1, p)


k = 5 * inv(7) % p
D = 8


def mons(d):
    return [
        (i, j, n - i - j) for n in range(d + 1) for i in range(n + 1) for j in range(n - i + 1)
    ]


basis = mons(D)
index_of = {e: a for a, e in enumerate(basis)}
deg = np.array(list(map(sum, basis)))
N = len(basis)
X, Y, Z = np.array(
    [
        (i, j, index_of[tuple(a + b for a, b in zip(e, f))])
        for i, e in enumerate(basis)
        for j, f in enumerate(basis)
        if deg[i] + deg[j] <= D
    ],
    dtype=np.int64,
).T
order = np.argsort(Z)
X, Y, Z = X[order], Y[order], Z[order]
starts = np.flatnonzero(np.r_[True, Z[:-1] != Z[1:]])
assert np.array_equal(Z[starts], np.arange(N))
dif = []
for j in range(3):
    dif.append(
        np.array(
            [
                (i, index_of[tuple(a + int(l == j) for l, a in enumerate(e))], e[j] + 1)
                for i, e in enumerate(basis)
                if deg[i] < D
            ],
            dtype=np.int64,
        ).T
    )
unit = np.zeros(N, dtype=np.int64)
unit[0] = 1


class Jet:
    """Total degree eight in three variables. Only differentiate within the known precision."""

    def __init__(self, v):
        self.v = v % p

    def __bool__(self):
        return bool(self.v.any())

    def __add__(self, h):
        return Jet(self.v + (h.v if isinstance(h, Jet) else int(h) % p * unit))

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v)

    def __sub__(self, h):
        return self + (-h)

    def __rsub__(self, h):
        return h + (-self)

    def __mul__(self, h):
        if isinstance(h, Jet):
            return Jet(np.add.reduceat(self.v[X] * h.v[Y], starts))
        return Jet(self.v * (int(h) % p))

    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return one
        if n == 1:
            return self
        return (self * self) ** (n // 2) * (self if n % 2 else 1)

    def derivative(self, i):
        a, b, c = dif[i]
        out = unit.copy()
        out[a] = self.v[b] * c
        return Jet(out)

    def __call__(self, a, b, c):
        assert a == b == c == 0
        return int(self.v[0])


def variables():
    return [
        Jet(np.eye(N, dtype=np.int64)[index_of[e]]) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    ]


one = Jet(unit)
zero = one * 0


def part(g, d):
    return Jet(g.v * (deg == d))


def cut(g, d=D):
    return Jet(g.v * (deg <= d))


def c0(g):
    return int(g.v[0])


def recip(g):
    s = one * inv(c0(g))
    for _ in (2, 4, 8, 16):
        s = s * (2 - g * s)
    assert not g * s - 1
    return s


def det(A):
    if len(A) == 1:
        return A[0][0]
    return cut(
        sum((-1) ** j * x * det([r[:j] + r[j + 1 :] for r in A[1:]]) for j, x in enumerate(A[0]))
    )


def inverse(A):
    h = recip(det(A))
    return [
        [
            cut((-1) ** (i + j) * h * det([r[:i] + r[i + 1 :] for r in A[:j] + A[j + 1 :]]))
            for j in range(3)
        ]
        for i in range(3)
    ]


def val(c, x):
    out = 0
    for a in reversed(c):
        out = out * x + a
    return out if isinstance(out, int) else cut(out)


def deriv(c):
    return [(i + 1) * a for i, a in enumerate(c[1:])]


def L(X):
    u, v, x, y, w = X
    return cut(k * (u**3 + u * w * y + v * x * y))


def equation(X, t):
    u, v, x, y, w = X
    return cut(
        sum(cut(a**3) ** 2 for a in X)
        + t * t
        + t * L(X)
        + k * cut(u**3 * v) * x * y
        + k * cut(u**2 * x * y) * w**2
        + k * u * v * cut(y**3 * w)
    )


def frame(P, d, z):
    # Matrix for the first seven variables, evaluated at seven binary parameters.
    start = [*P, *d]

    def pts(h, s):
        return [h[j] + s * h[5 + j] for j in range(5)]

    def eq(h):
        return [equation(pts(h, s), val(z, s) % p) for s in range(7)]

    h = [x * one for x in start]
    assert not any(eq(h))
    a, b, c = variables()
    cols = [
        [int(y.derivative(0)(0, 0, 0)) for y in eq(h[:j] + [h[j] + a] + h[j + 1 :])]
        for j in range(7)
    ]
    mat = nmod_mat(cols, p)
    M = mat.inv().transpose().tolist()
    h[7:] = [h[7] + a, h[8] + b, h[9] + c]
    for e in range(1, D + 1):
        r = [part(t, e) for t in eq(h)]
        for i, row in enumerate(M):
            h[i] -= sum(int(m) * t for m, t in zip(row, r))
    assert not any(eq(h))
    Q = [-L(pts(h, s)) - val(z, s) for s in range(4)]
    V = nmod_mat([[s**i for i in range(4)] for s in range(4)], p).inv()
    Q = [sum(int(x) * y for x, y in zip(row, Q)) for row in V.tolist()]
    return h, Q, int(mat.det())


def roots(z, Q):
    # Critical points are simple, so solve one homogeneous degree at a time.
    f = nmod_poly(z, p)
    g = nmod_poly([c0(x) for x in Q], p)
    R = f * g.derivative() - g * f.derivative()
    assert R.degree() == 4 and R.gcd(f * g * (f + g) * (f - g)).degree() == 0
    assert all(
        t.degree() == 3 and not t.gcd(t.derivative()).degree() for t in [f, g, f + g, f - g]
    )
    q0 = sorted(int(r) for r, n in R.roots())
    assert len(q0) == 4

    def wr(t):
        return cut(val(z, t) * val(deriv(Q), t) - val(deriv(z), t) * val(Q, t))

    T = []
    for s in q0:
        t = one * s
        for e in range(1, D + 1):
            t -= part(wr(t), e) * inv(R.derivative()(s))
        assert not wr(t)
        T.append(cut(val(Q, t) * recip(val(z, t))))
    return T, q0


def mark(t, aa, bb):
    # Normalized integral of t^aa (1+t)^bb, via its logarithmic derivative.
    a = c0(t)
    u, w = 0, 1
    f = t - a
    v = one
    out = zero
    for j in range(D):
        out += w * inv(j + 1) * v * f
        u, w = (
            w,
            ((aa * (1 + a) + bb * a - j * (1 + 2 * a)) * w + (aa + bb - j + 1) * u)
            * inv((j + 1) * a * (1 + a))
            % p,
        )
        v *= f
    return out


def grad(u):
    return [u.derivative(i) for i in range(3)]


def div(v):
    return sum(u.derivative(i) for i, u in enumerate(v))


def dot(a, b):
    return cut(sum(x * y for x, y in zip(a, b)))


def operators(T):
    # Compare the scalar and diagonal operators in two coordinate systems.
    aa = bb = -2 * inv(3) % p
    U = [mark(t, aa, bb) for t in T]
    J = [grad(x) for x in U[:3]]
    A = inverse(J)
    minor = det(J)
    K = grad(U[3])
    r = [dot(K, v) for v in zip(*A)]
    assert all(c0(x) for x in r)
    H = [
        [cut(K[i].derivative(j) - dot(r, [v[i].derivative(j) for v in J])) for j in range(3)]
        for i in range(3)
    ]
    info = (c0(minor), [c0(x) for x in r], c0(det(H)))
    print("Critical differentials and Hessian", *info)
    assert info == (5, [7, 5, 18], 4)
    M = inverse(H)

    def residual(G):
        d = grad(cut(G * recip(minor)))
        Y = [cut(minor * dot(row, d)) for row in M]
        return cut(recip(minor) * div(Y), D - 4)

    # Piola identity in the three independent mark coordinates
    def separate(G):
        d = grad(cut(G * recip(minor)))
        # xi-gradient, and inverse of d_b p
        g = [dot(row, d) for row in zip(*A)]
        R = [[dot(row, col) for col in J] for row in M]
        return [
            cut(recip(minor) * div([cut(minor * row[i] * g[i]) for row in R]), D - 4)
            for i in range(3)
        ]

    # Direct calculation of the double divergence in the normal coordinates.
    W = [grad(f) for f in r]
    detW = det(W)
    B = inverse(W)
    dmu = recip(detW)

    def dual(g):
        d = grad(g)
        return [dot(col, d) for col in zip(*B)]

    def direct(g):
        # (d p/d xi)_ij, times the density of the three-form in p
        U = [[cut(g * dmu * dot(row, col)) for col in zip(*A)] for row in W]
        assert all(not cut(U[i][j] - U[j][i], D - 2) for i, j in it.product(range(3), repeat=2))
        T = [sum(dual(u)[j] for j, u in enumerate(row)) for row in U]
        return [cut(detW * recip(minor) * dual(t)[i], D - 4) for i, t in enumerate(T)]

    return residual, separate, direct


def small(h, z, Q):
    P, d = h[:5], h[5:]
    m = [[P[i], d[i], *grad(P[i])] for i in range(5)]
    tau = cut(det(m) * recip(z[0] - Q[0]))
    a, b, c, e = z
    for i, j in ((0, 4), (1, 2), (1, 3)):
        W = cut(
            2 * P[i] * P[j] * (3 * b * e - c * c)
            - (P[i] * d[j] + P[j] * d[i]) * (9 * a * e - b * c)
            + 2 * d[i] * d[j] * (3 * a * c - b * b)
        )
        yield cut(W * tau)


base = ([2, 1, 2, 18, 10], [1, 0, 2, 3, 13], [11, 3, 1, 14])

box = [
    e
    for e in it.product(range(5), repeat=6)
    if sum(e) == 6 and (e[0] + 2 * e[-1]) % 3 == 0 and sum(e[3:]) % 2 and e[2] % 3 == 1
]
assert len(box) == 26


def gradient(X, t):
    u, v, x, y, w = X
    return [
        cut(a)
        for a in (
            6 * u**5
            + k
            * (
                (3 * u**2 + y * w) * t
                + 3 * u**2 * v * x * y
                + 2 * u * x * y * w**2
                + v * y**3 * w
            ),
            6 * v**5 + k * (x * y * t + u**3 * x * y + u * y**3 * w),
            6 * x**5 + k * (v * y * t + u**3 * v * y + u**2 * y * w**2),
            6 * y**5
            + k * ((u * w + v * x) * t + u**3 * v * x + u**2 * x * w**2 + 3 * u * v * y**2 * w),
            6 * w**5 + k * (u * y * t + 2 * u**2 * x * y * w + u * v * y**3),
        )
    ]


def compact(h, z, Q, i):
    # Express N G_i = A F_i + D Z C in degree ten.
    Xs = [[a + s * b for a, b in zip(h[:5], h[5:])] for s in range(11)]
    gram = []
    for s, X in enumerate(Xs):
        g = gradient(X, val(z, s) % p)[i]
        r = val(z, s) * (val(z, s) - val(Q, s))
        gram.append([g * s**j for j in range(6)] + [r * s**j for j in range(5)])
    M = nmod_mat([[c0(f) for f in row] for row in gram], p)
    if not M.det():
        return None
    solve_matrix = M.inv().transpose().tolist()

    def solve(r):
        return [cut(sum(int(x) * e for x, e in zip(row, r)), D - 1) for row in solve_matrix]

    a = [one * int(i == 5) for i in range(11)]
    c = solve(a)
    for j in range(1, D):
        err = [part(x - dot(c, m), j) for x, m in zip(a, zip(*gram))]
        c = [f + t for f, t in zip(c, solve(err))]
    assert all(not cut(x - dot(c, m), D - 1) for x, m in zip(a, zip(*gram)))
    weights = []
    for X, b in zip(Xs, c):
        terms = [[x, *grad(x)] for j, x in enumerate(X) if j != i]
        weights.append(
            cut((-1) ** (i + 1) * b * det(terms) * recip(z[3] * (z[3] - Q[3])), D - 1)
        )
    out = []
    for e in box:
        tot = zero
        for s, X, w in zip(range(11), Xs, weights):
            for j, (x, n) in enumerate(zip([*X[:2], one * val(z, s), *X[2:]], e)):
                if n:
                    w = cut(w * x ** (n // 3 if j == 2 else n), D - 1)
            tot += w
        out.append(tot)
    return out


def checksmall(h, z, Q, values):
    def lookup(m):
        return values[box.index(m)]

    smalls = []
    for i, j in [(0, 5), (1, 3), (1, 4)]:
        target = [0] * 6
        target[i] = target[j] = target[2] = 1

        def extra(*digits, source=tuple(target)):
            a = list(source)
            for t in digits:
                a[t] += 1
            return lookup(tuple(a))

        smalls.append(
            2 * extra(2, 2, 2) + k * (extra(0, 0, 0) + extra(0, 4, 5) + extra(1, 3, 4))
        )
    a = list(small(h, z, Q))
    q = c0(smalls[1]) * inv(c0(a[1])) % p
    assert q and all(not cut(A - q * B, D - 1) for A, B in zip(smalls, a))
    return q


def matrows(values):
    return nmod_mat(np.stack([v.v[: len(mons(D - 4))] for v in values], axis=1).tolist(), p)


def run():
    h, Q, j = frame(*base)
    T, q = roots(base[2], Q)
    N = det([[f, *grad(f)] for f in Q])
    data = j, [c0(t) for t in Q], c0(N), q, [c0(t) for t in T]
    print("Frame, conjugate, determinant, directions, values", *data)
    assert data == (8, [18, 1, 4, 9], 9, [6, 8, 13, 16], [2, 5, 16, 13])
    G = list(small(h, base[2], Q))
    vals = compact(h, base[2], Q, 0)
    assert vals is not None
    for i in range(1, 5):
        other = compact(h, base[2], Q, i)
        assert other is not None and all(not (a - b) for a, b in zip(vals, other))
    assert checksmall(h, base[2], Q, vals) == 7
    op, sep, direct = operators(T)
    assert [c0(g) for g in G] == [2, 6, 12]
    assert [c0(op(g)) for g in G] == [14, 13, 4]
    R = [op(g) for g in vals]
    cols = []
    for g, y in zip(vals, R):
        a, b, c = sep(g)
        assert not a + b + c - y
        assert all(not u - v for u, v in zip(direct(g), (a, b, c)))
        cols.extend([a - c, b - c])
    ranks = matrows(vals).rank(), matrows(R).rank(), matrows(cols).rank()
    print("Compact, scalar, diagonal differences", *ranks)
    assert ranks == (26, 26, 35)
    # Use one set of 35 columns to correct every compact input.
    C = matrows(cols)
    L = matrows(R)
    m, _ = C.rref()
    chosen = [next(j for j, t in enumerate(row) if t) for row in m.tolist()]
    B = nmod_mat([[int(row[j]) for j in chosen] for row in C.tolist()], p)
    solution = B.inv() * (-L)
    assert B * solution + L == nmod_mat(35, 26, p)
    print("Correction determinant", int(B.det()))
    assert int(B.det()) == 7


if __name__ == "__main__":
    run()
