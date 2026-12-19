"""Full elliptic direction traces at the two lifts of one spatial point.

Python 3.10+, python-flint 0.9 and NumPy. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement as pairs

import numpy as np
from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

P = 1009
K = 5 * pow(7, -1, P) % P
BASE = (1, 1, 1, 0, 2)
IDX = [0, 2, 3, 4]


def inv(t):
    return pow(int(t), -1, P)


def matrix(a):
    return nmod_mat(*a.shape, (a % P).ravel().tolist(), P)


def array(a):
    return np.array(a.tolist(), dtype=np.int64)


def form(X, t):
    """Here t is the cube of T."""
    u, v, x, y, w = X
    return (
        sum(a**6 for a in X)
        + t * t
        + K
        * (
            (u**3 + u * w * y + v * x * y) * t
            + u**3 * v * x * y
            + u**2 * x * y * w * w
            + u * v * y**3 * w
        )
    )


def second_form(t):
    ctx = nmod_mpoly_ctx.get(("u", "v", "x", "y", "w"), P)
    f = form(ctx.gens(), t)
    assert not f(*BASE)
    g = [f.derivative(i) for i in range(5)]
    d = np.array([int(h(*BASE)) for h in g])
    hess = np.array([[int(h.derivative(i)(*BASE)) for i in range(5)] for h in g])
    basis = np.eye(5, dtype=np.int64)
    basis[1, :] = -d * inv(d[1]) % P
    basis = basis[:, IDX]
    assert not (d @ basis % P).any()
    return int(d @ BASE % P), int(matrix(basis.T @ hess @ basis).det())


def incidence(t):
    ctx = nmod_mpoly_ctx.get(("a", "b", "c", "s"), P)
    a, b, c, s = ctx.gens()
    direction = (a, ctx.constant(0), b, ctx.constant(1), c)
    X = [x + s * v for x, v in zip(BASE, direction)]

    def coeff(f, j):
        return ctx.from_dict({(*e[:3], 0): int(r) for e, r in f.to_dict().items() if e[3] == j})

    Z = ctx.constant(t)
    for i in range(1, 4):
        Z -= inv(2 * t + K) * coeff(form(X, Z), i) * s**i
    F = form(X, Z)
    assert all(not coeff(F, i) for i in range(4))
    equations = [coeff(F, i) for i in range(4, 7)]
    o, l, n, q = [coeff(Z, i) for i in range(4)]
    H = [
        (3 * o * n - l * l) * inv(9),
        (9 * o * q - l * n) * inv(9),
        (3 * l * q - n * n) * inv(9),
    ]
    disc = l * l * n * n - 4 * l**3 * q - 4 * o * n**3 - 27 * o**2 * q**2 + 18 * o * l * n * q
    tangent = [v - l * inv(3 * t) * x for x, v in zip(BASE, direction)]
    weights = [
        (
            2 * BASE[i] * BASE[j] * H[2]
            - (BASE[i] * direction[j] + BASE[j] * direction[i]) * H[1]
            + 2 * direction[i] * direction[j] * H[0]
        )
        for i, j in pairs(range(5), 2)
    ]
    return equations, disc, tangent, weights, H[0]


def algebra(equations):
    """Degree 13 in a,b,c with highest total degree first."""
    cols = [
        (i, j, d - i - j)
        for d in range(13, -1, -1)
        for i in range(d + 1)
        for j in range(d + 1 - i)
    ]
    pos = {r: i for i, r in enumerate(cols)}
    rows = sum(sum(sum(m) <= 13 - g for m in cols) for g in [4, 5, 6])
    relations = nmod_mat(rows, len(cols), P)
    j = 0
    for g, f in zip([4, 5, 6], equations):
        assert f.total_degree() == g
        for m in cols:
            if sum(m) > 13 - g:
                continue
            for exp, coeff in f.to_dict().items():
                shifted = tuple(x + y for x, y in zip(m, exp[:3]))
                relations[j, pos[shifted]] = int(coeff)
            j += 1

    reduced, n = relations.rref()
    assert n == len(cols) - 120
    top = array(reduced)[:n]
    piv = np.argmax(top != 0, axis=1)
    free = sorted(set(range(len(cols))) - set(piv))
    assert max(sum(cols[i]) for i in free) <= 12
    normal = np.zeros((len(cols), 120), dtype=np.int64)
    normal[piv] = -top[:, free] % P
    normal[free] = np.eye(120, dtype=np.int64)
    mats = []
    for i in range(3):
        shifted = [tuple(t + int(j == i) for j, t in enumerate(cols[l])) for l in free]
        mats.append(normal[[pos[r] for r in shifted]].T)
    assert all((X @ Y % P == Y @ X % P).all() for X in mats for Y in mats)

    def remainder(f):
        v = np.zeros(120, dtype=np.int64)
        for r, t in f.to_dict().items():
            assert not r[3]
            v += int(t) * normal[pos[r[:3]]]
        return v % P

    powers = [normal[-1]]
    for _ in range(120):
        powers.append(mats[0] @ powers[-1] % P)
    change = array(matrix(np.column_stack(powers[:-1])).inv())
    minimal = nmod_poly((-change @ powers[-1] % P).tolist() + [1], P)
    assert minimal.gcd(minimal.derivative()).degree() == 0

    def poly(h):
        return nmod_poly((change @ remainder(h) % P).tolist(), P)

    # Independently substitute a,b,c into the equations and check 120 distinct a's.
    ctx = equations[0].context()
    abc = [poly(h) for h in ctx.gens()[:3]]
    assert abc[0] == nmod_poly([0, 1], P)

    def evaluate(h):
        out = nmod_poly([], P)
        for e, c in h.to_dict().items():
            v = nmod_poly([int(c)], P)
            for i in range(3):
                v = v * abc[i] ** e[i] % minimal
            out += v
        return out % minimal

    assert all(not evaluate(h) for h in equations)
    return poly, evaluate, minimal


def run(t, expected):
    equations, disc, tangent, weights, h0 = incidence(t)
    poly, evaluate, f = algebra(equations)
    assert all(poly(u) == evaluate(u) for u in [disc, *weights, *tangent, h0])
    g, reciprocal, _ = poly(disc).xgcd(f)
    assert g == 1
    derivative = f.derivative()

    def trace(a):
        return int(((a * derivative) % f)[119])

    vectors = [poly(tangent[i]) for i in IDX]
    mon = [x * y % f for x, y in pairs(vectors, 2)]
    rows = [poly(u) * reciprocal % f for u in weights]
    C = np.array([[trace(r * m) for m in mon] for r in rows])
    tests = []
    for i in (4, 6, 7):  # uw, vx, vy
        A = np.zeros((4, 4), dtype=np.int64)
        for (a, b), x in zip(pairs(range(4), 2), C[i]):
            A[a, b] = A[b, a] = x
        tests.append(int(matrix(A).det()))
    result = (*second_form(t), int(matrix(C[:10]).det()), *tests, trace(rows[6] * poly(h0)))
    print(t, *result)
    assert result == expected


if __name__ == "__main__":
    run(804, (251, 177, 147, 808, 616, 560, 978))
    run(925, (222, 806, 573, 183, 88, 989, 911))
