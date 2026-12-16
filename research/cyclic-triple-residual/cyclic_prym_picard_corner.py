"""The Picard graph at the two central charts. Prepared with OpenAI Codex assistance."""

import sympy as S

z, y, h, n, U, f, a, l, W, s, T = S.symbols("z y h n U f a ell W s T")
r, p, b, e, t = S.symbols("r p b epsilon beta")


def zero(expr):
    assert S.cancel(expr) == 0


def corner():
    k = (e * t) ** 3
    c, d = p / e, p * b / e
    ell = S.cancel(k * (r**3 + r * d + c * d))
    m = S.cancel(r**6 + k * ((r**3 + r**2) * c * d + r * d**3))
    zero(ell.subs(e, 0))
    zero((m - ell**2 / 4).subs(e, 0) - r**6 - t**3 * r * p**3 * b**3)
    zero(ell.subs(t, 0))
    zero(m.subs(t, 0) - r**6)
    angular = (1 + (e / b) ** 3) / 2
    zero(angular.subs(e, 0) - S.Rational(1, 2))
    print("Two components at shape infinity verified.")


def main():
    A = y * z - l * f / 2
    D = h * z - l / 2
    lam = -(1 + z) / 2
    H = 27 * n / S.Integer(4)
    K, J = H * y, h**3 + H * y
    rel = U * D**3 - H * A * (1 - z**2)
    P = A * (D**3 + 27 * n * A * lam * (lam + 1))
    zero(rel.subs(l, 0) - z * ((K + h**3 * U) * z**2 - K))
    zero(P - A * D**3 * (1 - U) - A * rel)
    zero(P.subs(l, 0) - y * z**2 * (J * z**2 - K))
    root = K / (K + h**3 * U)
    zero(K / (J * root) - 1 + h**3 * (1 - U) / J)
    coeff = (D**3 + 27 * n * A * lam**2) / (27 * A**2)
    zero(coeff.subs(l, 0) - (J * z + 2 * K + K / z) / (27 * y**2))
    zero(coeff.subs(l, 0).subs(z, K / (J * z)) - coeff.subs(l, 0))
    # On the normalized genus-two curve W^3=z^2(z^2-1).
    zero(-z**2 * (z**2 - 1) / z**6 - (1 / z**2) * (1 / z**2 - 1))
    zero((-W / z**2) / (1 / z) + W / z)
    zero((1 / z).diff(z) / (-W / z**2) - 1 / W)
    zero((1 / z) * (1 / z).diff(z) / (-W / z**2) ** 2 + z / W**2)
    zero((1 / z**2).diff(z) / (W / z**2) ** 2 + 2 * z / W**2)
    zero(z**2 * (z**2 - 1) / z**6 - (1 / z**2) * (1 - 1 / z**2))
    V = 1 - a + a * U
    zero(U * (1 - U) / (V * (1 - V)) - U / (a * V))
    print("Main component, genus-two involution and two-branch quotient verified.")


if __name__ == "__main__":
    corner()
    main()
