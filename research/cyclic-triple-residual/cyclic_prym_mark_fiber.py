"""One-fiber tests and a nonflat example.

Prepared with OpenAI Codex assistance.
"""

import sympy as sp


t, u = sp.symbols("t u")


def check(expr):
    """Check a rational function on u^3=1+t^3."""
    num, den = sp.fraction(sp.cancel(expr))
    rel = sp.Poly(u**3 - 1 - t**3, u, t)
    assert not sp.Poly(den, u, t).rem(rel).is_zero
    assert sp.Poly(num, u, t).rem(rel).is_zero


def deriv(f):
    return u**2 * sp.diff(f, t) + t**2 * sp.diff(f, u)


def test_example():
    check(deriv(u**3 - 1 - t**3))

    # Relative cohomology in the two-dimensional space spanned by
    # theta and theta/a, with a^2=t. Coefficients of derivatives of theta/a
    # against that same basis element are d[i].
    rate = -u**2 / (2*t)
    d = [sp.Integer(1)]
    for _ in range(3):
        d.append(sp.cancel(deriv(d[-1]) + rate*d[-1]))
    check(d[2] - (2*t**2/u - 3*u**2/(2*t))*d[1])
    assert d[1] != 0
    assert sp.Matrix([[1, 0], [1, d[1]]]).det() != 0

    # No use of a singular coordinate t as a parameter on E.
    at_branch = [sp.cancel(v.subs(u, 0)).subs(t, -1) for v in d]
    assert at_branch == [1, 0, 0, 1]
    assert sp.Poly(sp.cancel(d[3].subs(u, 0) - 1), t).rem(
        sp.Poly(t**3 + 1, t)).is_zero
    full = sp.Matrix([[1, 0], [1, at_branch[3]]])
    minus = sp.Matrix([[0, 0], [1, at_branch[3]]])
    assert full.rank() == 2 and minus.rank() == 1
    print("branch derivative coefficients", at_branch, "ranks", full.rank(), minus.rank())


def check_scalars():
    x, y = sp.symbols('x y')
    assert sp.cancel(sp.diff((1+x**3)**sp.Rational(-2, 3), x) /
                     (1+x**3)**sp.Rational(-2, 3) + 2*x**2/(1+x**3)) == 0
    # X^3=s, Y^2=1+s. Then dX/Y = h ds with h=1/(3 X^2 Y).
    h = 1 / (3*x**2*y)
    check_value = (sp.diff(h, x)/(3*x**2) + sp.diff(h, y)/(2*y))/h
    assert sp.cancel(check_value + 2/(3*x**3) + 1/(2*y**2)) == 0
    n = sp.symbols('n', positive=True, integer=True)
    i = sp.symbols('i', integer=True)
    assert sp.expand(sp.summation(i+1, (i, 1, n)) - n*(n+3)/2) == 0
    print("scalar logarithmic derivatives and wedge bound checked")


if __name__ == "__main__":
    check_scalars()
    test_example()
