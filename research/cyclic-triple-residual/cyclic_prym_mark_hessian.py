"""Algebra for the elliptic mark interpolation. Prepared with OpenAI Codex assistance."""

from sympy import Matrix, Poly, Symbol, cancel, diff, expand, symbols


def check(value):
    assert cancel(value) == 0, value


def local_calculus():
    t, u, g, h, j, s, p, q = symbols('t u g h j s p q')

    def v(expr):
        # Here h and j stand for v(g) and v^2(g), p and q for s' and s''.
        return (u**2 * (diff(expr, t) + p * diff(expr, s) + q * diff(expr, p))
                + t**2 * diff(expr, u) + h * diff(expr, g) + j * diff(expr, h))

    check(v(u**3 - 1 - t**3))
    check(v(v(s)) - u * (u**3 * q + 2 * t**2 * p))
    change = v(v(g * s)) / v(g * s) - v(v(s)) / v(s) - 2 * h / g
    check(change.subs(s, 0))
    check(v(1 / t) + (u / t)**2)
    check(v(u / t) + 1 / t**2 + (u**3 - t**3 - 1) / t**2)
    a, b, c = symbols('a b c')
    s2 = a + b * t + c * t**2
    hs = (1 + t**3) * diff(s2, t, 2) + 2 * t**2 * diff(s2, t)
    check(hs + 2 * c + 2 * a * t - 4 * c * (1 + t**3) - 2 * t * s2)
    print('chart, cocycle and quadratic identity checked')


def interpolation():
    t = Symbol('t')
    z = 1 + t**3
    for n in range(3, 16):
        s = sum(Symbol(f'a_{i}') * t**i for i in range(n + 1))
        h = (1 + t**3) * diff(s, t, 2) + 2 * t**2 * diff(s, t)
        r = Poly(2 * t**2 * diff(s, t), t).rem(Poly(z, t))
        assert r.degree() <= n - 1
        assert Poly(expand(h - r.as_expr()), t).rem(Poly(z, t)).is_zero
    print('remainder checks through degree', n)


def base_line():
    # Work over the exact field Q(sqrt(-3)).
    from sympy import I, sqrt
    w = (-1 + I * sqrt(3)) / 2
    roots = [-1, -w, -w**2]
    pencil = Matrix([[1, r] for r in roots])
    target = Matrix([2 * r**2 for r in roots])
    relation = Matrix([roots])
    assert pencil.rank() == 2
    assert pencil.row_join(target).rank() == 3
    for entry in relation * pencil:
        check(entry)
    check((relation * target)[0] + 6)
    print('affine rank 2, augmented rank 3, relation -6')


if __name__ == '__main__':
    local_calculus()
    interpolation()
    base_line()
