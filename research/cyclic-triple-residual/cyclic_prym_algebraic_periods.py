"""Exact small examples of the finite algebraic period test.

Run with Python 3 and SymPy. Prepared with OpenAI Codex assistance.
"""
from itertools import product

import sympy as sp


z, t, y = sp.symbols('z t y')


def linear_test(coeffs, finite):
    """Return tuples and polynomial bases for solutions with rational sixth power.

    Coefficients are in ascending derivative order. Use rational finite points
    on this test. The polynomial remainder includes all allowed zeros.
    """
    out = {}
    for powers in product(range(6), repeat=len(finite)):
        max_degree = (sum(powers) - 7) // 6
        if max_degree < 0:
            continue
        rate = -sum(sp.Rational(a, 6)/(z - s) for a, s in zip(powers, finite))
        symbols = sp.symbols('p0:' + str(max_degree + 1))
        value = sum(b*z**i for i, b in enumerate(symbols))
        equation = 0
        for c in coeffs:
            equation += c*value
            value = sp.diff(value, z) + rate*value
        numerator = sp.fraction(sp.cancel(equation))[0]
        rows = sp.Poly(numerator, z).all_coeffs()
        matrix, rhs = sp.linear_eq_to_matrix(rows, symbols)
        assert rhs.is_zero_matrix
        ker = matrix.nullspace()
        if ker:
            out[powers] = [sum(v[i]*z**i for i in range(len(symbols))) for v in ker]
    return out


def linear_examples():
    # Elliptic differential with exponents 4/6 and 3/6 at 0 and 1.
    result = linear_test([sp.Rational(2, 3)/z + 1/(2*(z-1)), 1], (0, 1))
    assert result == {(4, 3): [1]}
    print('sixth-power linear test', result)

    # This second scalar equation has only a logarithmic differential
    # at infinity, and hence cannot give an algebraic holomorphic period.
    assert not linear_test([1/(2*z) + 1/(2*(z-1)), 1], (0, 1))
    print('pole of order one at infinity rejected')


def quadratic_example():
    # z=t^2 on the elliptic curve b^2=1+t^3, rho dz = dt/b.
    # Distinct logarithmic derivatives give two independent solutions.
    rate = -1/(2*t**2) - 3*t/(4*(1+t**3))
    second = sp.cancel(sp.diff(rate, t)/(2*t) + rate**2)
    coeffs = [(55*z**3 + 8)/(16*z**2*(z**3 - 1)),
              (10*z**3 - 1)/(2*z*(z**3 - 1)), 1]
    assert sp.cancel(rate - rate.subs(t, -t)) != 0
    assert sp.cancel(second + coeffs[1].subs(z, t**2)*rate
                     + coeffs[0].subs(z, t**2)) == 0
    # y=rho^6.  Check all coefficients of (6), including infinity.
    p = -(1+3*z**3)/(32*z**3*(1-z**3)**3)
    q = 1/(4096*z**6*(1-z**3)**3)
    root = 1/(64*t**6*(1+t**3)**3)
    other = root.subs(t, -t)
    assert sp.cancel(root - other) != 0
    assert sp.cancel(p.subs(z, t**2) + root + other) == 0
    assert sp.cancel(q.subs(z, t**2) - root*other) == 0
    for j, c in enumerate((p, q), 1):
        poly = sp.Poly(sp.cancel(c*(z*(z**3-1))**(6*j-1)), z)
        assert poly.degree() <= (6*j-1)*4 - 6*j-1

    # Independently operate only in the quadratic quotient over Q(z).
    field = sp.QQ.frac_field(z)

    def as_poly(a):
        return sp.Poly(a, y, domain=field)

    Q = as_poly(y**2 + p*y + q)
    assert Q.discriminant() and Q.nth(0)

    def reduce(a):
        num, den = sp.fraction(sp.cancel(a))
        return (as_poly(num)*sp.invert(as_poly(den), Q)).rem(Q).as_expr()

    dy = reduce(-sp.diff(Q.as_expr(), z)/sp.diff(Q.as_expr(), y))
    value = sp.Integer(1)
    equation = 0
    for i, c in enumerate(coeffs):
        equation += c*value
        if i + 1 < len(coeffs):
            value = reduce(sp.diff(value, z) + dy*sp.diff(value, y)
                           + dy*value/(6*y))
    assert reduce(equation) == 0
    assert reduce(equation + 1) == 1
    print('quadratic orbit of sixth powers, quotient test and perturbation checked')


if __name__ == '__main__':
    linear_examples()
    quadratic_example()
