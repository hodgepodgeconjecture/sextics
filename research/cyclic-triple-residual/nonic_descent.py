"""Exercise both polynomial gauges in the weight-two descent on an exact Fermat solution."""
import sympy as sp

from octic_source_lift import A, F, algebra, axes

X, x, w, y, a, b = axes


def along(field, p):
    return sum(n*p.diff(z) for n, z in zip(field, axes))


def verify(sextic, denominator, field):
    assert sp.expand(along(field, sextic) - A*denominator) == 0
    divergence = sum(n.diff(z) for n, z in zip(field, axes))
    obstruction = sp.expand(denominator*divergence - along(field, denominator))
    assert sp.Poly(obstruction, *axes).rem(sp.Poly(sextic, *axes)).is_zero


def koszul_gauge(sextic, coefficient):
    return [6*sextic*coefficient*int(z == w) - coefficient*sextic.diff(w)*z for z in axes]


if __name__ == '__main__':
    assert sp.Poly(F, x).LC() == 1
    assert all(e[2] % 3 == 0 for e in algebra.polynomial)
    branch = sp.Poly(7*F.subs(w, 0), X, x, y, a, b, modulus=5)
    fermat_branch = sp.Poly(7*sum(z**6 for z in (X, x, y, a, b)), X, x, y, a, b, modulus=5)
    assert branch == fermat_branch

    sextic = sum(z**6 for z in axes)
    subset = (X, w, a)
    den = x*sum(z**6 for z in subset)
    field = [x*A*z/6 if z in subset else sp.Integer(0) for z in axes]
    change = w**2*a
    incoming = w**2*den + change*sextic
    altered = [w**2*n + k + A*change*z/6 for z, n, k in zip(axes, field, koszul_gauge(sextic, x**4))]
    verify(sextic, incoming, altered)

    quotient, remainder = sp.div(incoming, sextic, x)
    adjusted = [sp.expand(n - A*quotient*z/6) for n, z in zip(altered, axes)]
    coefficient = sp.cancel(adjusted[2].subs(w, 0)/(6*sextic.subs(w, 0)))
    assert quotient == change and coefficient == x**4
    corrected = [sp.cancel((n-k)/w**2) for n, k in zip(adjusted, koszul_gauge(sextic, coefficient))]
    descended = sp.cancel(remainder/w**2)
    assert sp.expand(descended-den) == 0 and all(sp.expand(n-m) == 0 for n, m in zip(corrected, field))
    verify(sextic, descended, corrected)
    print('Pinned branch and both weight-two polynomial gauges verified.')
