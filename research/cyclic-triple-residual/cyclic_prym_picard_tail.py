"""A Fermat Picard-tail calculation, prepared with OpenAI Codex assistance."""

import sympy as S

q, y, h, f, n, z, T, p, U, l, a, t, w, C, B = S.symbols("q y h f n z T p U l a t w C B")
v, e, m = S.symbols("v e m")


def check(x):
    assert S.cancel(x) == 0


def central():
    theta = y + h * q
    M = n * q**3 - theta**2
    # z represents T^3 and z' = -M'/(2z).
    u = (theta + z) / (theta - z)
    check((-2 * n * z * q**3 / (theta - z) ** 3 - u * (1 - u)).subs(n, (theta**2 - z**2) / q**3))
    up = u.diff(q) - u.diff(z) * M.diff(q) / (2 * z)
    check(up + n * q**2 * (theta + 2 * y) / (z * (theta - z) ** 2) + 2 * h * (z**2 + M) / (z * (theta - z) ** 2))
    check(M.diff(q).subs(n, theta**2 / q**3) - theta * (theta + 2 * y) / q)
    check((q + f) / (q * (3 * y + h * q)) - f / (3 * y * q) - (3 * y - h * f) / (3 * y * (3 * y + h * q)))
    check(-M.diff(q).subs(q, 0) / M.subs(q, 0) + 2 * h / y)
    check(-M.diff(q).subs(q, -3 * y / h) / (h * M.subs(q, -3 * y / h)) - 1 / y)
    check(-2 * h * f / (3 * y**2) + (3 * y - h * f) / (3 * y**2) - (y - h * f) / y**2)
    print("Elliptic point, differential and cubic residue sum verified.")


def angular():
    us = (1 + 1 / B**3) / 2
    check((us * (1 - us) + C**6 / (4 * B**6)).subs(C**6, 1 - B**6))
    check(-us.diff(B) * C**5 / B**5 * B**4 / C**4 - 3 * C / (2 * B**5))
    g = 1 + n * f**3
    b = (1 - 3 * n * f**2) ** 2 / (4 * g) - 3 * n * f
    check(b.diff(f) + 3 * n * (2 + f - n * f**3) ** 2 / (4 * g**2))
    check((4 * g * b).subs({f: q / p**2, n: p**6}) - 1 + 6 * q**2 * p**2 + (12 * q + 3 * q**4) * p**4)
    print("Fermat angular map and all surface factors verified.")


def smoothing():
    # l=ell, a=A/ell^3, e=D/ell, z=lambda.
    lam = -S.Rational(1, 2) - l * (f / 2 + l**2 * a) / (2 * y)
    A = -(1 + 2 * lam) * y - l * f / 2
    D = -(1 + 2 * lam) * h - l / 2
    v0 = -(y - h * f) / (2 * y)
    e0 = v0 + h * l**2 * a / y
    delta = 1 - l**2 * (f / 2 + l**2 * a) ** 2 / y**2
    check(A - l**3 * a)
    check(D - l * e0)
    check(4 * lam * (1 + lam) + delta)
    P = A * (D**3 + 27 * n * A * lam * (1 + lam))
    check(P - l**6 * a * (e0**3 - 27 * n * a * delta / 4))
    A, D = l**3 * a, l * e
    Q = D**3 + 27 * n * A * z * (1 + z)
    check((Q - 27 * n * A * z) * (l * t) ** 3 / (27 * A**2) - (e**3 + 27 * n * a * z**2) * t**3 / (27 * a**2))
    theta = (v**3 + 27 * n * a / 4) * t**3 / (27 * a**2)
    T0 = -w * t / (3 * a)
    T3 = T0**3
    rel = a * (v**3 - 27 * n * a / 4)
    check(((theta + T3) / (theta - T3)).subs(w**3, rel) - 27 * n * a / (4 * v**3))
    check(-T0 * v * t**2 / (3 * a) / (theta - T3.subs(w**3, rel)) - 3 * w / (2 * v**2))
    a0 = 4 * v**3 * U / (27 * n)
    check(rel.subs(a, a0) - 4 * v**6 * U * (1 - U) / (27 * n))
    print("Scaled incidence, all central branches and the elliptic limit verified.")


if __name__ == "__main__":
    central()
    angular()
    smoothing()
