"""Collinear triples on the wave curves at k=5/7.

Python 3.10+, python-flint 0.9 and SymPy.
Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod, nmod_mat, nmod_poly

p = 1009
k = nmod(5, p) / 7


def poly(x):
    return nmod_poly(x, p)


g = poly([0, 1])


def initialize(x, z, a, k=k):
    w = z * z - 4
    D = w - 4 * a * k * k
    m = k * x + a * k * k * w / D
    L = 3 * z * (k + 2 * a * k * k * (w + 2 * k) * x / D)
    c = k * k * x * x * (1 + a * (w + 4 * k)) / D
    G = 27 * z * z
    n = 1 + x**6
    th = a**4 * (1 + 4 * a) ** 5 * D**3
    return m, L, c, G, n, th


def equations(x, z, a, g, b, d, k=k):
    m, L, c, G, n, _ = initialize(x, z, a, k)
    A = (12 * m * m - g * g) / (4 * L)
    B = (6 * m**4 - g * b) / (2 * L**2)
    H = (4 * m**6 - b * b - 4 * L**3 * d) / 27
    E = A**4 - 3 * A * A * B + B * B + 2 * A * d + c
    J = A**3 * B - A * A * d - 2 * A * B * B + 2 * B * d + (3 * m - g) * L / G
    K = A**3 * d - 2 * A * B * d + d * d + n + (2 * m**3 - b) / G
    disc = 18 * A * B * d - 4 * A**3 * d + A * A * B * B - 4 * B**3 - 27 * d * d
    return E, J, K, A, B, H, disc


def elimination(x, z, a):
    m, L, c, G, n, _ = initialize(x, z, a)
    A = (12 * m * m - g * g) / (4 * L)
    h = (3 * m - g) * L / G
    N = g * (n + 2 * m**3 / G) - 6 * m**4 / G
    l = L**2 / G
    P1 = 3 * A**4 + 4 * c
    P0 = 8 * A * h
    Q2 = g * (4 * c - 21 * A**4)
    Q1 = -8 * g * A * h - 64 * l * A * A
    Q0 = g * (A**4 - 4 * c) ** 2 + 64 * A * A * (N + l * A * A)
    r1 = Q1**2 - Q2 * Q0 + P1 * Q2**2
    r0 = Q1 * Q0 + P0 * Q2**2
    R, rem = divmod(Q2 * r0**2 - Q1 * r0 * r1 + Q0 * r1**2, 4096 * Q2**2 * A**4)
    assert not rem and R.degree() == 43 and R.gcd(R.derivative()) == 1
    R = R / R.leading_coefficient()

    def inv(v):
        e, c, _ = v.xgcd(R)
        assert e == 1
        return c

    h = -r0 * inv(r1) % R
    B = (A * A - h) / 2
    b = (6 * m**4 - 2 * L * L * B) * inv(g) % R
    d = -(A**4 - 3 * A * A * B + B * B + c) * inv(2 * A) % R
    eq = [y % R for y in equations(x, z, a, g, b, d)]
    H = eq[5]
    assert not any(eq[:3])
    for f in (H, eq[6], Q2, A):
        inv(f)
    return R, b, d, H


def jac(values):
    vars = sp.symbols("x z a g b d")
    kk = sp.Rational(5, 7)
    t = equations(*vars, k=kk)
    m, L, _, _, _, th = initialize(*vars[:3], k=kk)
    eq = list(t[:3]) + [m, L, t[5], th]

    # use derivatives before substitution
    def at(v):
        r = v.subs(dict(zip(vars, map(int, values))))
        return nmod(int(r.p), p) / int(r.q)

    A = nmod_mat([[at(sp.diff(e, v)) for v in vars] for e in eq], p)
    block = nmod_mat([[A[i, j + 3] for j in range(3)] for i in range(3)], p)
    B = nmod_mat([[A[i, j] for j in range(3)] for i in range(3)], p)
    sol = -block.inv() * B
    R = nmod_mat([[int(i == j) for j in range(3)] for i in range(3)] + sol.tolist(), p)
    return R.tolist()[3:] + (A * R).tolist()[3:]


def lin(*terms):
    return [sum(a * u[i] for a, u in terms) for i in range(3)]


def add(u, v):
    return lin((1, u), (1, v))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def wedge(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1))]


def compute(x, z, a, g, b, d):
    m, L, _, _, _, th = initialize(x, z, a)
    E, J, K, _, _, H, disc = equations(x, z, a, g, b, d)
    assert E == J == K == 0 and H * disc
    dg, db, _, dm, dL, dH, dth = jac((x, z, a, g, b, d))
    dx, dz, da = [[nmod(int(i == j), p) for j in range(3)] for i in range(3)]
    q = lin((1 / (6 * H), dH))
    rho = lin((1, q), (1 / (6 * th), dth), (-1 / (3 * z), dz))
    S = lin((1, dg), (-g, q))
    T = lin((1, db), (-m * m, dg), (-2 * g * m, dm), (-3 * (b - g * m * m), q))
    M1 = lin((1 / (2 * L), S))
    M2 = lin((1 / (2 * L * L), T), ((g * g / 4 - 2 * m * m) / L, M1))
    N1 = wedge(lin((1, q), (-1 / L, dL), (1, rho)), M1)
    N2 = add(
        wedge(lin((3, q), (-2 / L, dL), (1, rho)), M2),
        wedge(lin((-4 * m / L, dm), (4 * m * m / L, q)), M1),
    )
    cont = dot(M2, N2)
    Y = H * th / z**2
    check = dot(M2, wedge(rho, dz))
    if x == 2:
        assert g == 739 and (int(cont), int(Y), int(check)) == (143, 66, 530)
        print("Contact 143, sixth power 66, pole test 530")
    return [wedge(M1, v) + wedge(M2, v) + [dot(N1, v), dot(N2, v)] for v in (dx, dz, da)]


def test(value, degrees):
    x, z, a = (nmod(t, p) for t in (value, 3, 1))
    R, b, d, H = elimination(x, z, a)
    assert sorted(s.degree() for s, e in R.factor()[1]) == degrees
    print("x =", value, "factor degrees", degrees)
    if value == 89:
        return
    rows = []
    for r, _ in R.roots():
        assert R.gcd(H - H(r)) == g - r
        rows += compute(x, z, a, r, b(r), d(r))
    if value == 35:
        assert nmod_mat(rows, p).rank() == 8
        print("Rank 8 for the two moments and primitive constraints")


def identities():
    A, B, d, c, j, N, l, y, g, u = sp.symbols("A B d c j N l y g u")
    q = u**3 + A * u**2 + B * u + d
    r = sp.rem(u**6, q, u)
    assert (
        sp.expand(
            r
            - (A**4 - 3 * A * A * B + B * B + 2 * A * d) * u**2
            - (A**3 * B - A * A * d - 2 * A * B * B + 2 * B * d) * u
            - (A**3 - 2 * A * B + d) * d
        )
        == 0
    )
    B = (A**2 - y) / 2
    d = -(A**4 - 3 * A * A * B + B * B + c) / (2 * A)
    P = y**3 + (3 * A**4 + 4 * c) * y + 8 * A * j
    assert sp.cancel(8 * A * (A**3 * B - A * A * d - 2 * A * B * B + 2 * B * d + j) - P) == 0
    Q = g * ((A**4 - 4 * c) ** 2 - 8 * A * j * y + (4 * c - 21 * A**4) * y * y) + 64 * A * A * (
        N + l * (A * A - y)
    )
    full = 64 * A * A * (g * (A**3 * d - 2 * A * B * d + d * d) + N + l * (A * A - y))
    assert sp.cancel(full - Q - g * y * P) == 0
    res = sp.Poly(sp.resultant(P, Q, y), A)
    assert min(i for (i,) in res.monoms()) == 4
    assert res.degree() == 24 and res.LC() == 4096 * g**3
    assert (
        max(2 * a + j + p + n for a, j, p, n in sp.Poly(res.as_expr(), A, g, j, N).monoms())
        == 51
    )
    # Sums against the derivative of 4U^3-27-(sU+t)^2
    U, s, t, M, R = sp.symbols("U s t M R")
    f = 4 * U**3 - 27 - (s * U + t) ** 2
    for power, ds, dt in [
        (0, 0, 0),
        (1, R * R / 2, 0),
        (2, R**4 * s**2 / 8 - M * R * R, R**4 / 2),
    ]:
        for v, out in ((U, ds), (1, dt)):
            r = sp.rem(2 * (R * R * U - M) ** power * v, f, U)
            assert sp.expand(r.coeff(U, 2) / 4 - out) == 0
    print("Remainder, resultant and interpolation identities checked")


if __name__ == "__main__":
    identities()
    test(89, [43])
    test(2, [1, 3, 39])
    test(35, [1, 1, 1, 1, 3, 9, 13, 14])
