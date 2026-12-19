"""Contact on a plane sextic and polynomial matrix lifts. OpenAI Codex assistance."""

from pathlib import Path

import sympy as sp
import yaml
from flint import nmod_mat

u, v, T, w, s, t = sp.symbols("u v T w s t")
z = u, v, w
k = sp.Rational(5, 7)
M = (
    u**6
    + w**6
    + (1 + s**6 + t**6) * v**6
    + k * (s * t * u**3 * v**3 + s * t * u**2 * v**2 * w**2 + t**3 * u * v**4 * w)
)
L = k * (u**3 + t * u * v * w + s * t * v**3)
F = w**6 + (M - w**6) + T**3 * L + T**6
h = u**4 * w**5 + (u * v**4 + u**3 * v**2) * w**4 + k * (t**3 / 2 + s * t) * u**5 * v**4
prime = 1009


def setup():
    path = Path(__file__).resolve().parents[2] / "data/cyclic-triple-residual/instance.rec"
    rec = yaml.safe_load(path.read_text())
    X = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    assert (
        sp.expand(sp.sympify(rec["F"]).subs(dict(zip(X, (u, v, T, s * v, t * v, w)))) - F) == 0
    )
    assert sp.sympify(rec["A"]) == X[0] ** 3 * X[3] ** 3 and rec["q"] == 1
    assert (
        sp.det(
            sp.Matrix([sp.diff(f, d) for f in (-s * v, -t * v) for d in (s, t)]).reshape(2, 2)
        )
        == v**2
    )

    # Characteristic-zero checks modulo M, then (u^5,v^5) or its square.
    def trim(P, order):
        r = sp.Poly(sp.rem(P, M, w), *z)
        return {e: c for e, c in r.terms() if c and e[0] // 5 + e[1] // 5 < order}

    for XQ, z0 in ((u * w, 1), (s * v**2, s), (t * v**2, t)):
        assert trim(XQ * v**2 * h, 1) == {(4, 4, 5): z0}
    assert trim(h**2, 2) == {}
    print("Protected socle 1,s,t and order two over Q(s,t)")


def fermat():
    # p=u-alpha*v.  The two chosen roots b,c satisfy b^6=c^6=-1.
    p, alpha, b, c = sp.symbols("p alpha b c")
    G = sp.cancel(((p + alpha * v) ** 6 - (alpha * v) ** 6) / p)

    def W(r):
        pol = sp.div(w**6 + T**6, w - r * T, w)
        assert sp.expand(pol[1] - (r**6 + 1) * T**6) == 0
        return pol[0]

    N = sp.Matrix([[p**10, p**4 * (w - b * T) * W(c)], [p**4 * (w - c * T) * W(b), G**2]])
    D = sp.expand(N.det())
    for a in (b, c):
        D = sp.rem(D, a**6 + 1, a)
    assert sp.expand(D - p**8 * ((p * G) ** 2 - (w**6 + T**6) ** 2)) == 0
    P0 = sp.Matrix([p**5, -G])
    assert all(sp.rem(f, w**6 + p * G, w) == 0 for f in N.subs(T, 0) - P0 * P0.T)
    assert all(
        sp.expand(d) == 0
        for d in N.diff(T).subs(T, 0) - p**4 * w**5 * (c - b) * sp.Matrix([[0, 1], [-1, 0]])
    )
    # Reduce in v with G, modulo p^5, w^6.
    q = s * v**4 * p**4 * w**5 * (c - b)
    assert sp.expand(sp.rem(q, G, v) - q) == 0 and sp.degree(G, v) == 5
    print("Fermat determinant, first jet and nonzero trace coefficient s(c-b)")


def basis(n, power):
    return [
        (i, n - i - j, j)
        for j in range(6)
        for i in range(n - j + 1)
        if i // 5 + (n - i - j) // 5 < power
    ]


def lifts():
    # All computations here are at s=2,t=3 modulo 1009.
    p = prime

    def reduce_coeff(expr):
        a = sp.cancel(expr.subs({s: 2, t: 3}))
        return sum(
            (int(val.p) * pow(int(val.q), -1, p) % p) * u**i * v**j * w**l * T**r
            for (i, j, l, r), val in sp.Poly(a, *z, T).terms()
        )

    Fp = reduce_coeff(F)
    H = reduce_coeff(h)

    def mono(e):
        i, j, l = e
        return u**i * v**j * w**l

    def terms(poly):
        q = sp.rem(poly, Fp.subs(T, 0), w, domain=sp.ZZ[u, v])
        return {(i, j, l): int(a) % p for (i, j, l), a in sp.Poly(q, *z).terms() if a and a % p}

    def coeff(expr, order):
        # Full reduction before truncation, including the moving cubic and T^6.
        rem = sp.rem(expr, Fp, w, domain=sp.ZZ[u, v, T])
        return terms(sp.expand(rem).coeff(T, order))

    maps = {}

    def solve(k0, err):
        rows = basis(20 - k0, 2)
        cols = basis(11 - k0, 2)
        images = [terms(2 * H * mono(e)) for e in cols]
        data = [[m.get(e, 0) for m in images] + [(-err.get(e, 0)) % p] for e in rows]
        left = nmod_mat([r[:-1] for r in data], p)
        maps[k0] = left
        M0 = nmod_mat(data, p)
        rref, r = M0.rref()
        print(
            "Order, rows, columns, rank, augmented rank",
            k0,
            len(rows),
            len(cols),
            left.rank(),
            r,
        )
        if k0 == 6:
            assert left.rank() == 21 and len(rows) == 30 and r == 22
            return
        assert left.rank() == r == len(rows)
        Z = 0
        for i in range(r):
            j = next(j for j in range(len(cols)) if int(rref[i, j]))
            Z += int(rref[i, len(cols)]) * mono(cols[j])
        return Z

    A, B, D, C = u**10, u**5 * v**5, v**10, T * H

    def det():
        return A * D - B**2 + C**2

    for j in range(2, 6):
        if j >= 3:
            C += T ** (j - 1) * solve(j, coeff(det(), j))
        for (i, l, r), a in coeff(det(), j).items():
            if i >= 10:
                D -= a * T**j * mono((i - 10, l, r))
            elif l >= 10:
                A -= a * T**j * mono((i, l - 10, r))
            else:
                assert i >= 5 and l >= 5
                B += (a * pow(2, -1, p) % p) * T**j * mono((i - 5, l - 5, r))
    assert all(not coeff(det(), j) for j in range(6))
    solve(6, coeff(det(), 6))
    print("Substitution verified through T^5")

    # Leading quadrics in the nine-dimensional quotient at order six.
    # Use a nine-dimensional subspace of the homogeneous freedom at order four.
    ker = null_rows(maps[4])
    cok = null_rows(maps[6].transpose())
    assert (len(ker), len(cok)) == (21, 9)
    vectors = nmod_mat([[pow(i, j, p) for j in range(21)] for i in range(2, 11)], p) * nmod_mat(
        ker, p
    )
    assert vectors.rank() == 9 and (maps[4] * vectors.transpose()).rank() == 0
    R = basis(14, 2)
    U = basis(7, 2)
    # Evaluate a basis of the dual quotient on the products of the 33 monomials.
    reductions = {}
    for i, e in enumerate(U):
        for g in U[: i + 1]:
            m = tuple(r + l for r, l in zip(e, g))
            if m not in reductions:
                reductions[m] = terms(mono(m))

    def product_value(row, e, f):
        rep = reductions[tuple(r + j for r, j in zip(e, f))]
        return sum(a * rep.get(m, 0) for a, m in zip(row, R)) % p

    matrices = []
    for row in cok:
        form = nmod_mat([[product_value(row, e, f) for f in U] for e in U], p)
        matrices.append(vectors * form * vectors.transpose())
    assert all(B == B.transpose() for B in matrices)
    print("Quadrics on a nine-dimensional slice", hilbert(matrices))


def null_rows(matrix):
    """One row per free variable in the right kernel."""
    p = matrix.modulus()
    reduced, r = matrix.rref()
    cols = matrix.ncols()
    pivots = [next(j for j in range(cols) if reduced[i, j]) for i in range(r)]
    result = []
    for j in range(cols):
        if j not in pivots:
            v = [0] * cols
            v[j] = 1
            for i, k0 in enumerate(pivots):
                v[k0] = -int(reduced[i, j]) % p
            result.append(v)
    assert (matrix * nmod_mat(result, p).transpose()).rank() == 0
    return result


def hilbert(matrices):
    """Build successive homogeneous quotients by commuting the first two slots."""
    p = prime
    r = 9
    rows = [[int(a) for a in m.entries()] for m in matrices]
    for i in range(r):
        for j in range(i):
            row = [0] * (r * r)
            row[i * r + j] = 1
            row[j * r + i] = -1
            rows.append(row)
    values = [1, r]
    expected = [1, 9, 36, 84, 126, 126, 84, 36, 9, 1, 0]
    for d in range(2, 11):
        prev = values[-1]
        N, n = nmod_mat(rows, p).nullspace()
        values.append(n)
        assert n == expected[d]
        if not n:
            break
        # (i,a) indexes x_i times the a-th basis member in degree d-1.
        Q = [line[:n] for line in N.tolist()]
        rows = []
        for i in range(r):
            for j in range(i):
                for a in range(prev):
                    row = [0] * (r * n)
                    row[i * n : (i + 1) * n] = Q[j * prev + a]
                    row[j * n : (j + 1) * n] = [-v for v in Q[i * prev + a]]
                    rows.append(row)
    assert values == expected
    return values


if __name__ == "__main__":
    setup()
    fermat()
    lifts()
