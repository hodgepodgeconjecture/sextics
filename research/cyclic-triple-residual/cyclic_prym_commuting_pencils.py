"""Commuting pencils for the full contact trace at T = 0.

Python 3.10+, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat

p = 37


def inv(x):
    return pow(int(x), -1, p)


k = 5 * inv(7) % p
A = [7, 1, 13, 11, 14]
d = [6, 0, 20, 36, 9]
r = [0, 0, 1, 11, 1]
roots = [11, 12, 16, 20, 33]
points = [
    (1, t, z)
    for t, z in [
        (0, 11),
        (0, 12),
        (0, 16),
        (0, 20),
        (1, 31),
        (1, 34),
        (3, 24),
        (3, 30),
        (5, 22),
        (5, 30),
    ]
]


def mat(a):
    return nmod_mat([[int(x) % p for x in row] for row in a], p)


def trans(a):
    return [list(row) for row in zip(*a)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % p


def det(c):
    return int(mat(c).det())


def scale_add(x, s, y):
    return [(a + s * b) % p for a, b in zip(x, y)]


def pos(v, t, z):
    return [(a * v + b * t + c * z) % p for a, b, c in zip(A, d, r)]


def F(X, t):
    u, v, x, y, w = X
    h = t**3
    return (
        u**6
        + v**6
        + x**6
        + y**6
        + w**6
        + h * h
        + k
        * (
            (u**3 + u * w * y + v * x * y) * h
            + u**3 * v * x * y
            + u**2 * x * y * w**2
            + u * v * y**3 * w
        )
    )


def grad(X, t):
    u, v, x, y, w = X
    h = t**3
    return [
        a % p
        for a in [
            6 * u**5
            + k
            * (
                (3 * u**2 + y * w) * h
                + 3 * u**2 * v * x * y
                + 2 * u * x * y * w**2
                + v * y**3 * w
            ),
            0,  # fixed v
            6 * x**5 + k * (v * y * h + u**3 * v * y + u**2 * y * w**2),
            6 * y**5
            + k * ((u * w + v * x) * h + u**3 * v * x + u**2 * x * w**2 + 3 * u * v * y**2 * w),
            6 * w**5 + k * (u * y * h + 2 * u**2 * x * y * w + u * v * y**3),
        ]
    ]


def lift():
    c = F(d, 1) % p
    V = mat([[t**j for j in range(7)] for t in range(7)]).inv()
    J = []
    for t in range(7):
        X = pos(1, t, 0)
        assert (F(X, t) - c * t**6) % p == 0
        G = grad(X, t)
        G = G[:1] + G[2:]
        J.append(G + [t * x for x in G])
    J = (V * mat(J)).tolist()
    M = mat([row[:6] for row in J[:6]])
    rhs = mat([row[6:] for row in J[:6]])
    H = (-M.inv() * rhs).tolist() + [[1, 0], [0, 1]]
    assert (mat(J[:6]) * mat(H)).rank() == 0
    dc = [int(x) for x in (mat(J[6:]) * mat(H)).tolist()[0]]
    print("Contact Jacobian, scalar, differential", M.det(), c, dc)
    assert int(M.det()) == 28 and c == 0 and dc == [30, 33]

    def spatial(row):
        return [int(row[0]), 0, *map(int, row[1:4])]

    da, db = map(spatial, zip(*H))
    return c, da, db, scale_add(da, -dc[0] * inv(dc[1]), db)


def mon(n):
    return [(n - i - j, i, j) for i in range(n + 1) for j in range(n + 1 - i)]


def ev(e, x):
    return x[0] ** e[0] * x[1] ** e[1] * x[2] ** e[2] % p


def monrow(n, x):
    return [ev(e, x) for e in mon(n)]


def value(C, x):
    return dot(C, monrow(5, x))


def smooth(C):
    M = []
    order = {e: i for i, e in enumerate(mon(10))}
    for i in range(3):
        for a in mon(6):
            row = [0] * 66
            for b, c in zip(mon(5), C):
                if b[i]:
                    row[order[tuple(s + t - (j == i) for j, (s, t) in enumerate(zip(a, b)))]] = (
                        c * b[i]
                    )
            M.append(row)
    return mat(M).rank()


def quintic(lam):
    # Interpolate on a triangular grid in z=1.
    pts = [(i, j, 1) for i, j, _ in mon(5)]
    V = mat([monrow(5, x) for x in pts])
    vals = mat([[F(pos(v, t, z), t) - lam * t**6] for v, t, z in pts])
    C = [int(row[0]) for row in (V.inv() * vals).tolist()]
    assert value(C, (0, 0, 1))
    for v in range(7):
        for t in range(7):
            for z in range(7):
                assert not (F(pos(v, t, z), t) - lam * t**6 - z * value(C, (v, t, z))) % p
    assert all(not value(C, x) for x in points)
    assert [z for z in range(p) if value(C, (1, 0, z)) == 0] == roots
    J = mat([monrow(3, x) for x in points])
    print("Gradient rank, interpolation determinant", smooth(C), J.det())
    assert smooth(C) == 66 and J.det()
    return C


def pencils(C):
    Z, n = mat([monrow(4, x) for x in points]).nullspace()
    assert n == 5
    H = trans(Z.tolist())[:n]
    ix = {e: i for i, e in enumerate(mon(5))}

    def times(h, i):
        out = [0] * 21
        for a, x in zip(mon(4), h):
            out[ix[tuple(b + int(i == j) for j, b in enumerate(a))]] = int(x)
        return out

    U = [times(h, i) for i in range(2) for h in H] + [C]
    W = [times(h, 2) for h in H]
    R, rank = mat(U).rref()
    assert rank == 11
    indices = [next(j for j, x in enumerate(row) if x) for row in R.tolist()]

    def sub(rows):
        return mat([[row[j] for j in indices] for row in rows])

    E = sub(W) * sub(U).inv()
    assert E * mat(U) == mat(W)
    P = mat([row[:5] for row in E.tolist()])
    Q = mat([row[5:10] for row in E.tolist()])
    I = P**0
    for t in range(6):
        for z in range(6):
            assert (
                int((z * I - P - t * Q).det()) * value(C, (0, 0, 1)) - value(C, (1, t, z))
            ) % p == 0
    V = []
    for z in roots:
        ker, m = (P - z * I).nullspace()
        assert m == 1
        V.append([row[0] for row in ker.tolist()])
    S = mat(trans(V))
    return S.inv() * P * S, S.inv() * Q * S


def verify(P, Q, lam, da, db, delta):
    I = P**0
    G = det([A, r, d, da, db])
    traces = []
    directions = []
    independent = []
    fixed = []
    for j, z in enumerate([0, *roots]):
        X = pos(1, 0, z)
        g = grad(X, 0)
        R = inv(dot(g, r))
        w = -dot(g, d) * R % p
        D = scale_add(d, w, r)
        directions.append(w)
        if j:
            move = [0, 0, z, 0, 0]
            V = scale_add(delta, -dot(g, delta) * R, r)
            W = scale_add(move, -dot(g, move) * R, r)
            assert not dot(g, V) and not dot(g, W)
            fixed.append(det([X, r, D, V, W]) * X[1] * X[2] * R % p)
            i = j - 1
            assert all(int(P[i, h]) == z * int(h == i) for h in range(5))
            assert int(Q[i, i]) == w
            independent.append(F(D, 1) % p)
        Y = scale_add(da, -dot(g, da) * R, r)
        Z = scale_add(db, -dot(g, db) * R, r)
        assert not dot(g, Y) and not dot(g, Z) and not dot(g, D)
        assert det([X, r, D, Y, Z]) == G
        traces.append(G * X[1] * X[2] * R % p)
    print("Five velocities", directions[1:])
    print("Line and residual traces", traces[0], traces[1:], sum(traces[1:]) % p)
    print("Uncoupled sixth coefficients", independent)
    print("Fixed member", fixed, sum(fixed) % p)
    assert traces == [22, 4, 25, 33, 36, 28] and not sum(traces) % p
    assert fixed == [9, 21, 34, 6, 4] and not sum(fixed) % p
    assert independent == [0, 36, 17, 26, 22]
    assert any(x != lam for x in independent)
    for t in range(7):
        x = [(a + t * b) * I + c * (P + t * Q) for a, b, c in zip(A, d, r)]
        assert all(a * b == b * a for a in x for b in x)
        assert F(x, t * I) == lam * t**6 * I


if __name__ == "__main__":
    c, x, y, b = lift()
    P, Q = pencils(quintic(c))
    verify(P, Q, c, x, y, b)
