"""Higher terms on the paired planes. Characteristic-five identities."""
import sympy as sp


def low():
    x, c, d, f, u, v = sp.symbols('x c d f u v')
    t = 1-x**2
    j = c*t+d*x+f*x**2
    mixed = sp.Poly(t**4*j**2, x)

    def zero(p):
        assert sp.Poly(p, c, d, f, u, v, modulus=5).is_zero

    zero(mixed.nth(3)+mixed.nth(9)-4*d*f)
    zero((mixed.nth(0)+mixed.nth(10)-d**2).subs(f, 0))
    zero((mixed.nth(1)+mixed.nth(11)).subs(f, 0))
    for i in range(5):
        m = sp.Poly(x**2*t**i*j**(4-i), x)
        zero((m.nth(3)+m.nth(9)).subs(f, 0))
    fifth = sp.Poly((1+x**2)**5*(c*t+d*x), x)
    zero(fifth.nth(1)+fifth.nth(11)-2*d)
    rhs = sp.Poly(x**2*(1+x**2)*(u+x+v*x**2)**3, x)
    zero(rhs.nth(3)-3*u**2)
    zero(rhs.nth(9)-3*v**2)
    print('Low valuation: the three projected identities and the index sum verified.')


def high_configuration():
    a, b, c, z, t = sp.symbols('a b c z t')
    T = 1-t**2
    J = 1+z*t+t**2
    B = a+b*t+c*t**2
    coeff = sp.Poly(t**2*(1+t**2)*B**3-T**4*J**2, t).nth
    rows = [coeff(i) for i in (3, 4, 8, 9)]
    rows += [z**5*(coeff(j)+coeff(j+10))-2*coeff(j+5) for j in range(3)]
    basis = sp.groebner(rows, a, c, b, z, order='grevlex', modulus=5)
    assert basis.is_zero_dimensional
    gb = basis.fglm(order='lex')
    test = [a-b*(z**7+z**5+z**3), c-b*(z**7+z**5+z**3),
            b**3-z**7+z**5+z, (z**2+1)**4]
    assert all(gb.reduce(g)[1] == 0 for g in test)
    assert sp.rem(z**7+z**5+z**3, z**2+1, z) == -z
    assert sp.rem(z**7-z**5-z, z**2+1, z) == -3*z
    extra = sp.Poly(t**2*(1+t**2)*B**3-T**4*t**2, t).nth
    infinity = [extra(i) for i in (3, 4, 8, 9)]+[extra(j)+extra(j+10) for j in range(3)]
    assert list(sp.groebner(infinity, a, b, c, modulus=5)) == [1]
    print('At or above one third: only z=2,-2 and the common-factor configurations survive.')


def high_coefficients():
    a, b, c, d, j, x, A, B = sp.symbols('a b c d j x A B')
    rhs = sp.Poly((x**2-1)**2*(x**2+1)*(a*x**2+b*x+c)**3, x)

    def zero(p):
        assert sp.Poly(p, a, b, c, d, j, A, B, modulus=5).is_zero

    zero(rhs.nth(9)-b*(2*a**2+a*c+b**2))
    zero(rhs.nth(4)-(3*a**2*c+3*a*b**2-3*a*c**2-3*b**2*c-c**3))
    zero(rhs.nth(1)-3*b*c**2)
    assert [rhs.nth(i).subs({b: 0, c: 0}) for i in (5, 8, 10)] == [0, -a**3, -a**3]
    # Each nonzero coefficient of the first power of d has a unit
    # leading factor in the plane constants A and B.
    u = j+d*x
    for v0, y0 in ((A, B*u), (B*u, A), (B*u, u)):
        mixed = (x*x-1)*x**6*(v0*y0**3+y0)
        row = sp.Poly(mixed, x).nth(9)
        polynomial = sp.Poly(row, d, j)
        assert polynomial.coeff_monomial(d) != 0
        assert len(sp.Poly(polynomial.coeff_monomial(d), A, B, modulus=5).terms()) == 1
    print('High valuation: the ninth, fourth and first coefficients verified.')


if __name__ == '__main__':
    low()
    high_configuration()
    high_coefficients()
