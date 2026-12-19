"""Leading compact trace on the discriminant surface.

Python 3.10+, python-flint 0.9, NumPy. Prepared with OpenAI Codex assistance.
"""

from cyclic_prym_critical_marks import (
    D,
    L,
    basis,
    box,
    c0,
    cut,
    det,
    dot,
    equation,
    gradient,
    k,
    one,
    p,
    part,
    recip,
    variables,
    zero,
)
from flint import fmpq, fmpq_poly, nmod_mat, nmod_poly

P = [2, 1, 3, 5, 16]
d = [8, 4, 16, 17, 3]


def z(q):
    return (q**2 + q**3) % p


def pt(h, q):
    return [h[j] + q * h[j + 5] for j in range(5)]


def frame():
    def eq(h):
        return [equation(pt(h, q), z(q)) for q in range(7)]

    h = [x * one for x in P + d]
    assert not any(eq(h))
    a, b, _ = variables()
    J = [0, 2, 3, 4, 5, 6, 7]
    cols = [[c0(y.derivative(0)) for y in eq(h[:j] + [h[j] + a] + h[j + 1 :])] for j in J]
    mat = nmod_mat(cols, p)
    M = mat.inv().transpose().tolist()
    r = [c0(2 * z(q) + L(pt(h, q))) for q in range(7)]
    hs = [0] * 10
    for i, row in zip(J, M):
        hs[i] = -sum(int(m) * t for m, t in zip(row, r)) % p
    h[8] += a
    h[9] += b
    for e in range(1, D + 1):
        r = [part(t, e) for t in eq(h)]
        for i, row in zip(J, M):
            h[i] -= sum(int(m) * t for m, t in zip(row, r))
    assert not any(eq(h))

    def jac(q):
        J = [
            [c0(x), d[j], hs[j] + q * hs[j + 5], c0(x.derivative(0)), c0(x.derivative(1))]
            for j, x in enumerate(pt(h, q))
        ]
        return int(nmod_mat(J, p).det())

    print("Evaluation", jac(0))
    assert jac(0) == 8
    C = [L(pt(h, q)) + 2 * z(q) for q in range(9)]
    V = nmod_mat([[q**i for i in range(4)] for q in range(4)], p).inv()
    c = [sum(int(x) * y for x, y in zip(row, C)) for row in V.tolist()]
    assert all(not (t - sum(y * q**i for i, y in enumerate(c))) for q, t in enumerate(C))
    f = nmod_poly([c0(x) for x in c], p)
    assert f.degree() == 3 and not f.gcd(f.derivative() * nmod_poly([0, 0, 1, 1], p)).degree()
    print("Jacobian and cubic", mat.det(), f)
    assert int(mat.det()) == 16 and f == nmod_poly([14, 0, 9, 14], p)
    assert all(c0(x) for x in gradient(pt(h, -1), 0))
    return h, C, c[-1]


def leading(h, C, lc, i):
    Xs = [pt(h, q) for q in range(9)]
    M = []
    for q, X in enumerate(Xs):
        g = gradient(X, z(q))[i]
        M.append([g * q**j for j in range(4)] + [C[q] * q**j for j in range(1, 6)])
    T = nmod_mat([[c0(f) for f in row] for row in M], p)
    R = T.inv().transpose().tolist()

    def solve(r):
        return [cut(sum(int(x) * e for x, e in zip(row, r)), D - 1) for row in R]

    a = [one * int(j == 3) for j in range(9)]
    c = solve(a)
    for j in range(1, D):
        err = [part(x - dot(c, m), j) for x, m in zip(a, zip(*M))]
        c = [f + t for f, t in zip(c, solve(err))]
    assert all(not cut(x - dot(c, m), D - 1) for x, m in zip(a, zip(*M)))
    weights = []
    for X, b in zip(Xs, c):
        terms = [
            [h[j], h[j + 5], x.derivative(0), x.derivative(1)] for j, x in enumerate(X) if j != i
        ]
        weights.append(cut((-1) ** (i + 1) * b * det(terms) * recip(lc), D - 1))
    out = []
    for e in box:
        tot = zero
        for q, X, w in zip(range(9), Xs, weights):
            for j, (x, n) in enumerate(zip([*X[:2], one * z(q), *X[2:]], e)):
                if n:
                    w = cut(w * x ** (n // 3 if j == 2 else n), D - 1)
            tot += w
        out.append(tot)
    return out


def run():
    h, C, lc = frame()
    t = leading(h, C, lc, 0)
    for i in range(1, 5):
        assert all(not (x - y) for x, y in zip(t, leading(h, C, lc, i)))

    # The three quadratic combinations have a single residue at zero.
    minor = [[x, h[j + 5], x.derivative(0), x.derivative(1)] for j, x in enumerate(h[:5]) if j]
    ratio = -det(minor) * recip(gradient(h[:5], 0)[0])
    assert (c0(ratio) * c0(C[0])) % p == 8
    for i, j in ((0, 5), (1, 3), (1, 4)):

        def term(*v, pair=(i, j)):
            indices = (*pair, 2, *v)
            return t[box.index(tuple(indices.count(y) for y in range(6)))]

        r = 2 * term(2, 2, 2) + k * (term(0, 0, 0) + term(0, 4, 5) + term(1, 3, 4))
        assert not cut(r - ratio * h[i] * h[j - 1], D - 1)

    def rows(r):
        return [
            [int(f.v[i]) for i, e in enumerate(basis) if not e[2] and sum(e) <= r] for f in t
        ]

    ranks = [nmod_mat(rows(r), p).rank() for r in range(D)]
    print("Ranks", ranks)
    assert ranks == [1, 3, 6, 10, 15, 21, 26, 26]
    R = nmod_mat(rows(6), p)
    piv = []
    for row in R.rref()[0].tolist():
        piv.append(next(i for i, x in enumerate(row) if x))
    T = nmod_mat([[row[j] for j in piv] for row in R.tolist()], p)
    print("Omitted columns and determinant", [j for j in range(28) if j not in piv], T.det())
    assert piv == list(range(26)) and int(T.det()) == 9
    example()


def example():
    t = fmpq_poly([0, 1])
    A = t**2 + 1
    B = 2 * t**3 + 3 * t + 2
    delta = B**2 - A**3

    def residue(f, h, g):
        assert g.gcd(g.derivative()) == 1
        a, b, _ = h.xgcd(g)
        assert a == 1
        return ((f * b) % g)[g.degree() - 1] / g[g.degree()]

    U = 9 * A**4 - 8 * A * B**2
    V = 3 * A**2 * (4 * A * B**2 - U) - 8 * B**4
    assert V**2 - U**3 == (2 * B) ** 6 * delta
    values = []
    for n in range(4):
        f = t**n
        c = residue(-3 * B * f, A, delta)
        assert residue(3 * f, B, A) == residue(-3 * f, A, B) == c
        for v in range(1, 5):
            assert residue(3 * B * A**2 * f, delta, A**3 - v * delta) == c
        assert residue(-3 * V * f, 2 * B * U, delta) == c / 2
        assert residue(-3 * V * f, 2 * U * delta, B) == 3 * c / 2
        values.append(c)
    assert values == [fmpq(i, 5) for i in (-3, 6, 3, -6)]
    assert B * A.derivative() - 2 * A * B.derivative() / 3 == 4 * t - 2
    assert 4 * values[1] - 2 * values[0] == 6
    print("Example", values)


if __name__ == "__main__":
    run()
