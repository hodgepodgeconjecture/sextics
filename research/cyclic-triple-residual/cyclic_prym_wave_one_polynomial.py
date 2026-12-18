"""Exact checks for cyclic-prym-wave-one-polynomial.md.

Python 3.10 or later with SymPy and python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod, nmod_mat, nmod_poly

P = 1009
x, z, a, u = sp.symbols("x z a u")
variables = (x, z, a)
point = {x: 2, z: 3, a: 1}
k = sp.Rational(5, 7)
w = z**2 - 4
D = w - 4 * a * k**2
G = 27 * z**2
m = k * x + a * k**2 * w / D
L = 3 * z * (k + 2 * a * k**2 * (w + 2 * k) * x / D)
c = k**2 * x**2 * (1 + a * (w + 4 * k)) / D
I = m**2 + L * u
J = 2 * m**3 + 3 * m * L * u + G * (u**6 + c * u**2 + x**6 + 1)
T6 = -G * a**4 * (1 + 4 * a) ** 5 * D**3
B = (400 * a * a + 1739 * a + 196) / (a * (1 + 4 * a))


def val(r):
    v = sp.sympify(r).subs(point)
    return nmod(int(sp.numer(v)), P) / nmod(int(sp.denom(v)), P)


def poly(r):
    return nmod_poly([int(val(t)) for t in reversed(sp.Poly(r.subs(point), u).all_coeffs())], P)


def jet(r):
    return poly(r), [poly(r.diff(y)) for y in variables]


def inv(r, f):
    gcd, s, _ = r.xgcd(f)
    assert gcd == 1
    return s


def dot(v, w):
    return sum(b * c for b, c in zip(v, w))


def cross(v, w):
    return [v[i] * w[j] - v[j] * w[i] for i, j in ((1, 2), (2, 0), (0, 1))]


U = poly(u)
zero = poly(sp.Integer(0))
Q, dQ = jet((J**2 - 4 * I**3) / G**2)
lam = [val(L.diff(y) - 2 * L * G.diff(y) / (3 * G)) for y in variables]


def systems(g, dg, moment, expected):
    h = g.degree()
    n = 12 + h
    F = Q * g + 1
    dF = [g * r + Q * t for r, t in zip(dQ, dg)]
    fp = F.derivative()
    assert F.gcd(fp) == 1 and F.gcd(Q) == 1 and Q.gcd(Q.derivative()) == 1
    assert F.gcd(poly(I)) == 1
    assert max(r.degree() for r in dF) <= n - 4
    ip = inv(fp, F)
    dt = [-q * ip % F for q in dF]

    def coeffs(r, mass=0):
        assert r.degree() <= n + 2
        return [int(r[j]) for j in range(n + 3)] + ([int(mass)] if moment else [])

    # D_0,...,D_3 then K_0,...,K_{h-2}, grouped by base coordinate.
    columns = {}
    for i in range(3):
        for j in range(4):
            r = (
                U**j * (Q.derivative() * dg[i] - g.derivative() * dQ[i])
                - 6 * (U**j).derivative() * dF[i]
            )
            columns["D", i, j] = coeffs(r, lam[i] if j == 3 else 0)
    for i in range(3):
        for j in range(h - 1):
            columns["K", i, j] = coeffs(6 * U**j * dF[i])
    for j in range(4):
        columns["C", 3, j] = coeffs(6 * U**j * fp)

    for normal in range(3):
        keys = [key for key in columns if key[1] != normal]
        mat = nmod_mat([columns[key] for key in keys], P)
        assert mat.det() == expected[normal]
        # A nonzero test state. Verify with the original rational differential.
        A = [sum((7 * i + 3 * j + 2) * U**j for j in range(h - 1)) for i in range(3)]
        rhs = coeffs(6 * int(val(B)) * F - dot(cross(dQ, dg), A), 3 * val(z) / n)
        known = {key: i + 7 for i, key in enumerate(columns) if key[1] == normal}
        rhs = [
            (t - sum(known[key] * columns[key][i] for key in known)) % P
            for i, t in enumerate(rhs)
        ]
        sol = (nmod_mat([rhs], P) * mat.inv()).tolist()[0]
        known.update(zip(keys, sol))
        Y = [sum(int(known["D", i, j]) * U**j for j in range(4)) for i in range(3)]
        K = [sum(int(known["K", i, j]) * U**j for j in range(h - 1)) for i in range(3)]
        C = sum(int(known["C", 3, j]) * U**j for j in range(4))
        du = [
            6 * Q * (y.derivative() - v) - Q.derivative() * y + t
            for y, v, t in zip(Y, K, cross(dQ, A))
        ]
        assert fp * (6 * C * Q - dot(Y, dQ)) - dot(dF, du) == 6 * int(val(B)) * Q * F
        if moment:
            # Trace h(t) as the top coefficient of h F' reduced modulo F.
            hI, tI = jet(I)
            hJ, tJ = jet(J)
            phi = [
                2 * hI * (b + hJ.derivative() * v) - 3 * hJ * (c0 + hI.derivative() * v)
                for b, c0, v in zip(tJ, tI, dt)
            ]
            residues = [y + r for y, r in zip(Y, cross(dt, A))]
            coeff = dot(phi, residues) * inv(-3 * int(val(G) ** 2) * Q, F) * fp % F
            assert [(coeff * U**j % F)[n - 1] for j in range(3)] == [0, 0, 1 / (9 * val(z))]
    print("Degree", n, "determinants", expected)
    return F, dt


def primitive_rank(F, dt):
    # Take coefficients in the separated mark algebra. This is dual to
    # tracing against arbitrary multipliers by the perfect trace pairing.
    columns = []

    def vec(forms):
        return [int(q[i]) for q in forms for i in range(12)]

    for q in [Q.derivative(), 12 * U * Q - U**2 * Q.derivative()]:
        for j in range(3):
            columns.append(vec([q if i == j else zero for i in range(3)]))
    rows = []
    for r, t in zip(dQ, dt):
        log = (r + Q.derivative() * t) * inv(Q, F) % F
        quotient = [zero]
        for i in reversed(range(13)):
            quotient.append((U * quotient[-1] + log * Q[i] - r[i] - t * Q.derivative()[i]) % F)
        assert quotient[-1] == 0
        rows.append(quotient[1:-1][::-1])
    for i in range(F.degree()):
        forms = [nmod_poly([int(q[i]) for q in row], P) for row in rows]
        for j in range(3):
            columns.append(vec(cross(forms, [int(t == j) for t in range(3)])))
    assert nmod_mat(columns[:6], P).rank() == 6
    assert nmod_mat(columns, P).rank() == 36
    print("All 30 primitive entries including the elliptic part")


def log_check(F, dt):
    t = 102
    assert F(t) == 0
    w0 = val(T6) * Q(t)
    assert w0 == 872 and F.gcd(Q * val(T6) - w0) == U - t

    def on_mark(jet_data):
        f, df = jet_data
        return f(t), [b(t) + f.derivative()(t) * du(t) for b, du in zip(df, dt)]

    i, di = on_mark(jet(I))
    j, dj = on_mark(jet(J))
    h, dh = on_mark(jet(T6))
    q, dq = on_mark((Q, dQ))
    first = [2 * i * r - 3 * j * s for r, s in zip(dj, di)]
    second = [r / h + s / q for r, s in zip(dh, dq)]
    assert cross(first, second) == [123, 455, 735]
    print("Separated logarithmic mark and three nonzero coefficients")


if __name__ == "__main__":
    systems(U**5 + 1, [zero] * 3, False, [56, 962, 314])
    f, motion = systems(*jet(u**6 + x - 1), True, [139, 383, 982])
    primitive_rank(f, motion)
    log_check(f, motion)
