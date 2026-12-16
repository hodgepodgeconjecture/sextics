"""Scalar checks for the elliptic pencil norm criterion. Requires SymPy."""

import sympy as sp


def verify():
    z, x, y, t = sp.symbols("z x y t")
    # eta = dz / (3 X^2 Y), with X^3=z and Y^2=1+z
    deriv = lambda f: sp.diff(f, x) / (3*x**2) + sp.diff(f, y) / (2*y)
    a = 3*x**2*y
    assert deriv(x**3) == deriv(y**2) == 1
    log_a = sp.Rational(2, 3)/z + sp.Rational(1, 2)/(1+z)
    assert sp.cancel(deriv(a)/a - log_a.subs(z, x**3)).subs(
        y**2, 1+x**3).simplify() == 0
    assert (a**6-3**6*z**4*(1+z)**3).subs(
        x**12, z**4).subs(y**6, (1+z)**3) == 0

    # Relative Gauss-Manin derivative and ordinary divergence.
    factor = 3*z*(1+z)
    assert sp.cancel(factor.diff(z)-factor*log_a-(2+5*z)/2) == 0
    # On E times a fixed surface, Psi=eta times a fixed two-form.
    # Use the x coordinate and hence density 1/Y.
    speed = factor.subs(z, x**3) / (3*x**2)
    assert sp.cancel(speed.diff(x)-speed*3*x**2/(2*(1+x**3))
                     - (2+5*x**3)/2) == 0
    print("relative form, density and rational divergence checks passed")

    # Sixth power of the coefficient of the (multivalued) elliptic
    # differential in the local coordinate on the quotient.
    for change, index in [(t, 3), (t-1, 2), (1/t, 6)]:
        coeff6 = sp.cancel(change.diff(t)**6 / (change**4*(1+change)**3))
        power = 6 // index - 6
        assert sp.limit(coeff6/t**power, t, 0) == 1
        assert 1 + sp.Rational(power, 6) == sp.Rational(1, index)
        # Pullback to a fiber of multiplicity m. On the normalized
        # base change the coordinate upstairs has order index/gcd.
        m, N, g = sp.symbols("m N g")
        upstairs = (N+1)*index/g - 1
        normal = m/g - 1
        assert sp.cancel(upstairs-normal-index/g*(N+1-m/index)) == 0
        print("branch index", index, "sixth power has order", power)


if __name__ == "__main__":
    verify()
