"""A finite elimination for distinct ordinary roots in the collapsed chart."""
import sympy as sp
from sympy.polys.rings import ring


def equations():
    # s=l+m, t=x*l+y*m, dehomogenized at l=1. The leading B is
    # normalized to have coefficient one at m=0.
    m, x, y, q, r = sp.symbols('m x y q r')
    s, t = 1+m, x+y*m
    F = sp.Poly((s*t)**2*(s*s+t*t)*(1+q*m+r*m*m)**3, m).nth
    a, b = 1-x*x, 1-y*y
    system = [F(3), F(9), b*F(10)-a*F(12), a**6*F(12)-b**6*F(0)]
    lin = sp.Poly(a*F(2)-b*F(0), r)
    assert lin.degree() == 1
    modulus = sp.GF(5)
    modes = sp.Poly(lin.nth(1)-3*a*x**2*(1+x*x), q, x, y, modulus=5)
    assert modes.is_zero

    def reduce(expr):
        return sp.Poly(expr, q, x, y, modulus=5).as_expr()

    num, den = reduce(-lin.nth(0)), reduce(lin.nth(1))
    for equation in system:
        p = sp.Poly(equation, r)
        yield reduce(sum(p.nth(i)*num**i*den**(p.degree()-i) for i in range(p.degree()+1)))


def eliminate():
    ring3, q, _, _ = ring('q,x,y', sp.GF(5))
    first, *rest = [ring3.from_expr(f) for f in equations()]

    def coeff(f, j):
        return ring3.from_dict({(0, k, l): v for (i, k, l), v in f.terms() if i == j})

    assert first.degree() == 2
    u, v, w = [coeff(first, j) for j in (2, 1, 0)]
    for f in rest:
        # Pseudo-remainder and quadratic norm. No division by u.
        while f.degree() > 1:
            f = u*f-first*coeff(f, f.degree())*q**(f.degree()-2)
        a, b = coeff(f, 1), coeff(f, 0)
        norm = (u*b*b-v*a*b+w*a*a).drop(q)
        x, y = norm.ring.gens
        # Remove a factor allowed to vanish only on the diagonal.
        # Replacing y by x+t makes exact division a coefficient shift.
        shift = norm.compose(y, y+x)
        assert min(j for i, j in shift) == 6
        tail = norm.ring.from_dict({(i, j-6): value for (i, j), value in shift.items()})
        result = tail.compose(y, y-x)
        assert result*(y-x)**6 == norm
        yield result


def special_roots():
    u, x, q, r = sp.symbols('u x q r')
    for fixed in (1, -1, 2, -2):
        s, t = 1+u, fixed+x*u
        D = sp.Poly(s**2*t**2*(s**2+t**2), u)
        degree = 2 if fixed**2 == 1 else 3
        assert not sp.Poly(D.nth(degree), x, modulus=5).is_zero
    F = sp.Poly((x+u)**2*(1+(x+u)**2)*(1+q*u+r*u**2)**3, u)
    system = [(1-x**2)*F.nth(1)+2*x*F.nth(0), F.nth(3), F.nth(4)]
    basis = sp.groebner(system, q, r, domain=sp.GF(5).frac_field(x))
    assert list(basis) == [1]
    print('The fixed-root coefficients and the generic double-root test at valuation 1/4 pass.')


def rescaling():
    """Coefficients left by the zoom at a double root, at five."""
    y, h, b, c, d = sp.symbols('y h b c d')
    H = y**2+h
    B = b+c*y+d*y**2
    assert sp.Poly(sp.expand(H**4*B).coeff(y, 8)-b+h*d, b, c, d, h, modulus=5).is_zero
    for i in (3, 6, 7, 8):
        for f in (H**6, H**5, y*H**5):
            assert sp.Poly(f, y, h, modulus=5).as_expr().coeff(y, i) == 0
    assert sp.Poly((H*(c*y+d)**5).expand().coeff(y, 7)-c**5, h, c, d, modulus=5).is_zero
    assert sp.Poly((H*(c*y+d)**5).expand().coeff(y, 6), h, c, d, modulus=5).is_zero
    print('Double-root normal coefficients and the endpoint average verified.')


def main():
    polys = list(eliminate())
    x, y = polys[0].ring.gens
    both = polys+[p.ring.from_dict({(j, i): v for (i, j), v in p.items()}) for p in polys]
    degrees = [p.degree(y) for p in both]
    assert degrees == [23, 29, 29, 140, 138, 158]
    modulus = x**3+x+1
    specialized = [p.rem(modulus) for p in both]
    assert [p.degree(y) for p in specialized] == degrees
    gb = sp.groebner([p.as_expr() for p in specialized]+[modulus.as_expr()],
                     y.as_expr(), x.as_expr(), modulus=5)
    assert list(gb) == [1]
    print('No common projective y at x^3+x+1=0. Only finitely many ordered pairs can pass.')


if __name__ == '__main__':
    main()
    special_roots()
    rescaling()
