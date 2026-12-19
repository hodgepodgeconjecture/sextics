"""Contact coefficients and transport on the ordered pairs. OpenAI Codex assistance."""

from itertools import product
from pathlib import Path
from random import Random

import sympy as sp
import yaml
from flint import nmod_mat, nmod_poly

p = 1009
N = 6
m = N
c = 5 * m + 12
d = (N + 2) * c
b = 7
k = 5 * pow(7, -1, p) % p
R = (0, 1, 374, 634)
assert {x for x in range(p) if x**3 % p == 1} == set(R[1:])
labels = [
    a
    for a in product(range(5), repeat=6)
    if sum(a) == 6 and (a[0] - a[5]) % 3 == 0 and sum(a[3:]) % 2 and (a[2] + 1) % 3
]
cube = {i**3 % p: i for i in range(p)}


def Hermite():
    r, h = sp.symbols("r h")
    A = (r + h * r**2) * (1 - r**3) ** 3
    B = 16 * r**4 * ((r**3 - 1) / 3 + (r**3 - 1) ** 2 / 9)
    scale = (1 + r**3) ** 4
    assert sp.rem(A - scale * (r + h * r**2), r**3, r) == 0
    assert sp.rem(B, r**3, r) == 0
    assert sp.rem(A, (r**3 - 1) ** 3, r) == 0
    assert max(sp.degree(f, r) for f in (A, B)) <= 12
    for j in range(3):
        num = sp.fraction(sp.cancel(sp.diff(B / scale, r, j) - int(j == 1)))[0]
        assert sp.rem(num, r**3 - 1, r) == 0
    print("Two jets at all four centers checked over Q")


def polynomial(*a):
    return nmod_poly(list(a), p)


def inv(a):
    return pow(int(a) % p, -1, p)


def power(a, n):
    return a.pow_trunc(n, N + 1)


def M(u, x, y, w):
    return (
        u**6 + 1 + x**6 + y**6 + w**6 + k * (u**3 * x * y + u**2 * w**2 * x * y + u * y**3 * w)
    )


def L(u, x, y, w):
    return k * (u**3 + u * w * y + x * y)


def W(u, x, y, w):
    return 6 * w**5 + k * (2 * u**2 * w * x * y + u * y**3)


def check_data():
    root = Path(__file__).resolve().parents[2]
    rec = yaml.safe_load((root / "data" / "cyclic-triple-residual" / "instance.rec").read_text())
    u, v, t, x, y, w = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    a = sp.Poly(
        sp.sympify(rec["F"]).subs(v, 1) - M(u, x, y, w) - t**3 * L(u, x, y, w) - t**6,
        u,
        t,
        x,
        y,
        w,
    )
    assert all(int(7 * z) % p == 0 for z in a.coeffs())
    assert sp.expand(sp.diff(M(u, x, y, w), w) - W(u, x, y, w)) == 0
    assert [sum(e[2] == j for e in labels) for j in (0, 1, 3, 4)] == [33, 23, 8, 3]


def sample(rho, n, rng, used):
    # The input f on the plane can take the required values at the distinct x.
    lam = 0 if not rho else inv(4)
    for _ in range(5000):
        u, x, y = [rng.randrange(1, p) for _ in range(3)]
        if x in used:
            continue
        w = polynomial(0, 1)
        g = M(u, x, y, w) - lam * L(u, x, y, w) ** 2
        for a, order in sorted((int(a), h) for a, h in g.roots()):
            v = [u, x, y, a]
            z = -L(*v) * inv(1 + rho**3) % p
            if order == 1 and a and z and z in cube and W(*v) % p:
                used.add(x)
                yield (*v, cube[z])
                n -= 1
                if not n:
                    return
    raise AssertionError("Not enough regular sample points")


def path(rho, point):
    u0, x, y, w0, e0 = point
    r = polynomial(rho, 1)
    inv3 = (1 + r**3).inverse_series_trunc(N + 1)
    lam = (r**3 * inv3**2).truncate(N + 1)
    A = (r + b * r**2) * (1 - r**3) ** 3
    B = 16 * r**4 * ((r**3 - 1) * inv(3) + (r**3 - 1) ** 2 * inv(9))
    u, w, e = map(polynomial, (u0, w0, e0))
    scale4 = power(inv3, 4)
    for j in range(1, N + 2):
        ell = L(u, x, y, w).truncate(N + 1)
        m0 = W(u, x, y, w).truncate(N + 1)
        m1 = (m0 - inv(2) * k * u * y * ell).truncate(N + 1)
        F = (M(u, x, y, w) - lam * ell**2).truncate(N + 1)
        D = (
            power(u, d)
            - pow(u0, d, p)
            + power(u, d - c) * power(ell, 4) * scale4 * (A * power(m0, m) + B * power(m1, m))
        ).truncate(N + 1)
        E = (e**3 + ell * inv3).truncate(N + 1)
        if j == N + 1:
            assert not (F or D or E)
            break
        if j == 1:
            j0 = inv(d * pow(u0, d - 1, p))
            g0 = (
                6 * u0**5
                + k * (3 * u0**2 * x * y + 2 * u0 * w0**2 * x * y + y**3 * w0)
                - 2 * int(lam[0]) * int(ell[0]) * k * (3 * u0**2 + w0 * y)
            ) % p
            wbar = int((m1 if rho else m0)[0])
            assert wbar
        du = -int(D[j]) * j0 % p
        dw = -(int(F[j]) + g0 * du) * inv(wbar) % p
        de = (
            -(int(E[j]) + int(inv3[0]) * k * ((3 * u0**2 + w0 * y) * du + u0 * y * dw))
            * inv(3 * e0**2)
            % p
        )
        u[j], w[j], e[j] = du, dw, de
    assert not ((r * e) ** 6 + (r * e) ** 3 * ell + M(u, x, y, w)).truncate(N + 1)
    return u, w, e, g0, wbar


def rows(rho, point):
    u0, x, y, w0, e0 = point
    u, w, e, g0, W0 = path(rho, point)
    ell = L(*point[:4]) % p
    J = d * pow(u0, d - 1, p) * W0 % p
    V = pow(u0, d - c, p) * pow(W0, m, p) * pow(ell, 4, p) % p
    assert (int(u[1]) * J + V * W0) % p == 0

    def directional(du, dw):
        return (du - g0 * inv(W0) * dw) % p

    lnL = directional(k * (3 * u0**2 + w0 * y), k * u0 * y) * inv(ell) % p
    lnW = (
        directional(k * (4 * u0 * w0 * x * y + y**3), 30 * w0**4 + 2 * k * u0**2 * x * y)
        * inv(W0)
        % p
    )
    wder = W(u, x, y, w)
    for h in R[1:]:
        # Extract the actual pole in r, differentiating u along the path.
        E = e * h
        cols = []
        r = polynomial(rho, 1)
        Fw = wder + (r * E) ** 3 * k * u * y
        divisor = 3 * (r**2 if rho else 1) * (3 * rho**2 if rho else r**3 - 1) * E**5 * Fw
        Z = (u.derivative() * divisor.inverse_series_trunc(2)).truncate(2)
        for a, _, i, l, o, t in labels:
            value = pow(u0, a, p) * x**l * y**o * pow(w0, t, p) % p
            res = int((Z * u**a * x**l * y**o * w**t * (r * E) ** i)[0 if rho else 1])
            if rho:
                expected = (
                    -value * pow(rho * e0 * h, i, p) * V * inv(9 * rho**4 * (e0 * h) ** 5 * J)
                )
            elif i == 0:
                log = directional(a * inv(u0), t * inv(w0)) + 2 * (
                    (d - c) * inv(u0) + m * lnW + 4 * lnL
                )
                log -= (d - 1) * inv(u0) + 5 * inv(3) * lnL + lnW
                B = 2 * b * V - V**2 * inv(d * pow(u0, d - 1, p)) * log
                expected = value * B * inv(3 * (e0 * h) ** 5 * J)
            elif i == 1:
                expected = value * V * inv(3 * (e0 * h) ** 4 * J)
            else:
                expected = 0
            assert res == expected % p
            cols.append(res)
        yield cols


def replay():
    rng = Random(155)
    used = set()
    Z = []
    P = []
    for a in sample(0, 36, rng, used):
        Z.extend(rows(0, a))
    for a in sample(1, 12, rng, used):
        for rho in R[1:]:
            P.extend(rows(rho, a))
    assert nmod_mat(Z, p).rank() == 56
    assert nmod_mat([row.copy() for row in Z + P], p).rank() == 67
    print("Series through order", N, "degree", d, "mod", p)
    print("Rows", len(Z), len(P), "ranks 56, 67")


if __name__ == "__main__":
    Hermite()
    check_data()
    replay()
