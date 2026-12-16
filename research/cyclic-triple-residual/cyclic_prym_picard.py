"""Checks for the degree-three Picard correspondence. Prepared with OpenAI Codex assistance."""

import sympy as S

s, f, y, h, n, ell, l, X, Y, Z, t, w, x, u, g, a, d, b = S.symbols(
    "s f y h n ell l X Y Z t w x u g a d b"
)


def check(expr):
    assert S.cancel(expr) == 0


def flex():
    m = S.symbols("m")
    F = -1 - f - b * f**2 - n * f**3
    I, J, G = 1 - 3 * n * f**2, 2 + f - n * f**3, 1 + n * f**3
    R = 4 * G * (b + 3 * n * f) - I**2
    check(2 * F * F.diff(f, 2) - F.diff(f) ** 2 - R)
    f0 = S.cancel(F.subs(b, I**2 / (4 * G) - 3 * n * f))
    check(4 * G * f0 + J**2)
    check(
        (-1 - s - (I**2 / (4 * G) - 3 * n * f) * s**2 - n * s**3)
        - (-(J + I * (s - f)) ** 2 / (4 * G) - n * (s - f) ** 3)
    )
    check(I * f - J + 2 * G)
    print("Finite flex, slope and quartic verified.")


def hesse():
    A, B, C, D, z, beta, sigma = S.symbols("A B C D z beta sigma")
    r, q = y + ell * f / 2, h + ell / 2
    F0 = Y**3 + n * Z**3 - 2 * y * X**3 - 2 * h * X * Y * Z
    F1 = Y**3 - r * X**3 - q * X * Y * Z
    check(
        F1 + l * F0
        - ((-r - 2 * l * y) * X**3 + (1 + l) * Y**3 + n * l * Z**3
           + (-q - 2 * h * l) * X * Y * Z)
    )
    C0, Q = -A * beta**3, D**3 + 27 * A * B * C
    X0 = beta * Z - D * Y / (3 * A * beta)
    check(
        A * X0**3 + B * Y**3 + C0 * Z**3 + D * X0 * Y * Z
        - (Q / (27 * A * C)).subs(C, C0) * Y**3
    )
    check((-3 * A * beta) ** 3 * Q.subs(C, C0) / (27 * A * C0) - A * Q.subs(C, C0))
    # The invariant variable t is Y/beta.
    e = D / (3 * A)
    R = r + q * t * (1 + e * t) - (Q.subs({B: 1 + l, C: n * l}) - 27 * n * A * l) * t**3 / (27 * A**2)
    pulled = l * (-n * l * t**3 / A - A * (1 + e * t) ** 3 / l - 2 * y - 2 * h * t * (1 + e * t))
    check((pulled - R).subs({A: -r - 2 * y * l, D: -q - 2 * h * l}))
    print("Hesse pencil, its lines and the invariant cubic verified.")


def traces():
    r, q, beta = S.symbols("r q beta")
    A, D = -r - 2 * y * l, -q - 2 * h * l
    # Put z0=1/beta, z1=D*z0^2/(3A) and sigma=-w*z0/(3A).
    z0 = S.symbols("z0")
    z0p = z0 * r / (3 * A * l)
    z1 = D * z0**2 / (3 * A)
    z1p = z1.diff(l) + z1.diff(z0) * z0p
    sigma = -w * z0 / (3 * A)
    g0, g1 = r / l, z0 * q / l
    check(-A / l - 2 * y - g0)
    check(z0 * (-D / l - 2 * h) - g1)
    check(-z0p / (sigma * g0) - 1 / w)
    check((z0p * g1 / g0**2 - z1p / g0) / sigma**2 - D / w**2)
    check(-z0 * z0p / (g0 * sigma**2) + 3 * A / w**2)
    j = 2 * (h * r - y * q) / n
    H = j * Y * beta**3 - 3 * r * Z * beta**2 + 3 * r * beta + q * Y
    V = n - 2 * y * beta**3
    L = r * beta**3 / V
    W = 3 * n * r * beta / V
    check(A.subs(l, L) + n * r / V)
    check((D / A).subs(l, L) - (q + j * beta**3) / r)
    check(L.diff(beta) / W - beta / V)
    check(L.diff(beta) / W**2 - 1 / (3 * n * r))
    T = (6 * y + 2 * h * Y * Z) * beta**2 - (3 * n * Z**2 - 2 * h * Y) * beta
    K = beta * (j * Y * (1 + Z * beta) - 3 * r * Z**2)
    check(r * T - K * V - 2 * y * beta * (1 + Z * beta) * H)
    check(S.expand(K).coeff(beta, 2) / (j * Y) - Z)
    check(beta * K - Z * H - (j * Y * beta**2 - 3 * r * Z * beta - q * Y * Z))
    check(beta**2 * K - Z * beta * H - H + q * Y * Z * beta + 3 * r * beta + q * Y)
    print("All three forward traces and the reverse cubic moments verified.")


def sample():
    # A valid sample on the irreducible marked-flex family.
    n0, b0, m0, f0, h0, y0, ell0 = -2, -S.Rational(25, 4), -6, 1, -S.Rational(7, 2), -S.Rational(5, 2), 1
    r, q = y0 + ell0 * S.Rational(f0, 2), h0 + S.Rational(ell0, 2)
    j = S.cancel(2 * (h0 * r - y0 * q) / n0)
    check((y0 + h0 * (s - f0)) ** 2 - n0 * (s - f0) ** 3 + 1 + s + b0 * s**2 + n0 * s**3)
    assert all(S.discriminant(1 + s + z * s**2 + n0 * s**3, s) for z in (b0, m0))
    A, D = -r - 2 * y0 * l, -q - 2 * h0 * l
    Q = D**3 + 27 * n0 * l * (1 + l) * A
    P = S.expand(A * Q)
    assert S.degree(P, l) == 4 and S.discriminant(P, l)
    R = r + q * t * (1 + D * t / (3 * A)) - (Q - 27 * n0 * A * l) * t**3 / (27 * A**2)
    assert S.discriminant(R.subs(l, 1), t)
    H = q * t**3 + 3 * r * t**2 + 2 * j * y0
    assert S.discriminant(H, t)
    print("Open conditions verified at f=1, n=-2, ell=1, b=-25/4.")


if __name__ == "__main__":
    flex()
    hesse()
    traces()
    sample()
