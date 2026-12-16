"""Exact checks for the two rulings and the Picard rank, with OpenAI Codex assistance."""

import sympy as S

B, L, H, A, E, J, N = S.symbols("B L H A E J N")
C, D, a, k, h = S.symbols("C D a k h")
p = 1009


def zero(expr):
    assert S.cancel(expr) == 0


def equations():
    H0 = 1 + k * C * D * B + k * (C * D + D**3) * B**2
    H1 = H0 + a * k**2 * (1 + (1 + C) * D * B) ** 2
    r, c, d = 1 / B, C / B, D / B
    s = B**3 / L
    ell = k * (r**3 + r * d + c * d)
    m = r**6 + k * (r**3 * c * d + r**2 * c * d + r * d**3)
    P = m + a * ell**2
    n = N / B**6
    zero(P * B**6 - H1)
    G = L**3 + B**3 * L**2 + H * L + N * B**3
    zero(L**3 * (1 + s + P * s**2 + n * s**3) - G.subs(H, H1))
    disc = B**6 * H**2 - 4 * H**3 - 4 * N * B**12 + 18 * N * B**6 * H - 27 * N**2 * B**6
    zero(S.discriminant(G, L) - disc)
    zero(B**18 * (P**2 - 4 * P**3 - 4 * n + 18 * n * P - 27 * n**2) - disc.subs(H, H1))
    U = (B**6 - 3 * H) * L**2 + B**3 * (H - 9 * N) * L + H**2 - 3 * N * B**6
    W = 2 * G.diff(L) * U - 3 * G * U.diff(L)
    zero(W**2 - 4 * U**3 + 27 * disc * G**2)
    zero(U.diff(L) * G - S.Rational(2, 3) * U * G.diff(L) + W / 3)
    R = L**2 + N
    M = L**2 + A
    Q = (
        E**2 * J**2 * L**2
        - 4 * R * E**3 * L
        - 4 * J**3 * M * L**2
        - 27 * R**2 * M**2
        + 18 * R * E * J * M * L
    )
    zero(S.discriminant(G.subs(H, A + E * B + J * B**2), B) - L**2 * Q)
    print("Both discriminants, cubic pullback and elliptic covariants verified.")
    return H1, disc, Q


def test_point(H1, disc, Q):
    args = {C: 1, D: 2, k: 5 * pow(7, -1, p) % p, a: 1 + h}
    Hs = S.Poly(H1.subs(args), B, h, modulus=p).as_expr()
    Ns = (C**6 + D**6).subs(args)
    H0 = Hs.subs(h, 0)
    q = S.Poly(
        Q.subs({A: H0.subs(B, 0), E: H0.coeff(B, 1), J: H0.coeff(B, 2), N: Ns}),
        L,
        modulus=p,
    )
    delta = S.Poly(disc.subs({H: Hs, N: Ns}), B, h, modulus=p)
    g = S.Poly(delta.as_expr().subs(h, 0), B, modulus=p)
    for f, degree in ((g, 12), (q, 8)):
        assert f.degree() == degree and f.nth(0) != 0 and f.gcd(f.diff()).degree() == 0
    print(f"At C=1, D=2, a=1 modulo {p}, both discriminant factors are squarefree.")
    return g, delta


def derivatives(g, delta):
    """Reduce derivatives against dB/z by exact rational differentials."""
    inv = S.invert(g.diff(), g)
    numerator = S.Poly(1, B, h, modulus=p)
    rows = []
    for j in range(8):
        R = S.Poly(numerator.as_expr().subs(h, 0), B, modulus=p)
        for i in range(j, 0, -1):
            U = R * inv % g
            V = (R - U * g.diff()).exquo(g)
            R = V + U.diff().mul_ground(6 * pow(6 * i - 5, -1, p))
        assert R.degree() <= 10
        rows.append([int(R.nth(i)) % p for i in range(11)])
        numerator = numerator.diff(h) * delta - numerator * delta.diff(h).mul_ground(
            (6 * j + 1) * pow(6, -1, p)
        )
    det = int(S.Matrix(rows)[:, :8].det()) % p
    assert det == 401
    print(f"Rank 8, minor in powers 0 through 7 has determinant {det}.")


def lattice():
    gram = S.Matrix(
        [
            [0, 3, 1, 1, 1, 1],
            [3, 0, 0, 0, 0, 0],
            [1, 0, -2, 1, 0, 0],
            [1, 0, 1, -2, 0, 0],
            [1, 0, 0, 0, -2, 1],
            [1, 0, 0, 0, 1, -2],
        ]
    )
    assert gram.det() == -81
    print("Six prescribed classes have determinant -81.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    derivatives(*test_point(*equations()))
    lattice()
