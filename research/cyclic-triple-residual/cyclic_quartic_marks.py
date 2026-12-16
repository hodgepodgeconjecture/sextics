"""The common marked quadratic on the degree-two collapsed boundary."""
import sympy as sp
from sympy.polys.rings import ring


def first_scale():
    x, q, r, g = sp.symbols('x q r g')
    F = (1-x**2)**2*(1+x**2)*(1+q*x+r*x**2)**3
    e = sp.Poly(F, x).nth
    rows = [e(3), e(9), e(2)-g, e(10)-g**5, e(12)-g**6]
    assert list(sp.groebner(rows, q, r, g, modulus=5)) == [1]
    print('The endpoint equations through valuation one quarter generate the unit ideal.')


def general_point():
    field, r, h, w = ring('r,h,w', sp.GF(5))
    modulus = r**3+r+1
    assert all((i**3+i+1) % 5 for i in range(5))

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v)).rem(modulus)

    def fifth(p):
        return [(x**5).rem(modulus) for x in p]

    def fermat(p):
        return dot(fifth(p), p)

    def ell(p):
        return (p[1]**3+p[0]*p[2]*p[3]).rem(modulus)

    p = [field.one, r**2, r, 3*r**2+3*r]
    n = [2*r**2+2*r+4, 3*r**2+3*r+2, 3*r**2+4*r+2, field.zero]
    assert not fermat(p) and ell(p) and fermat(n)
    assert fifth(fifth(p)) != p
    assert not dot(fifth(p), n) and not dot(p, fifth(n))
    q = [a+h*b for a, b in zip(n, p)]
    assert fermat(q) == fermat(n)

    def coeff(slots, i):
        c = [field.one]
        for j in slots:
            c = [(p[j]*l+q[j]*u).rem(modulus) for l, u in zip(c+[0], [0]+c)]
        return c[i]

    def m(i):
        return (coeff((0, 3, 3, 3), i)+coeff((1, 1, 1, 3), i)).rem(modulus)

    assert m(0)
    mixed = (0, 1, 1, 1, 2, 3)
    Q = (sum(a**4*b**2 for a, b in zip(p, q))+coeff(mixed, 2)).rem(modulus)
    C = (3*sum(a**3*b**3 for a, b in zip(p, q))+coeff(mixed, 3)).rem(modulus)
    E = (coeff((1, 1, 1), 1)+coeff((0, 2, 3), 1)).rem(modulus)
    normal = (Q+w*m(0)).rem(modulus)
    cubic = ((C+w*m(1))*ell(p)-2*E*normal).rem(modulus)
    for z in (2, -2):
        for extra in (normal, cubic):
            eq = [x.as_expr() for x in (modulus, ell(q), z*w**3-fermat(n), extra)]
            gb = sp.groebner(eq, h.as_expr(), w.as_expr(), r.as_expr(), modulus=5)
            assert list(gb) == [1]
    print('Both marked endpoints and both remaining coefficient tests have empty fibers.')


if __name__ == '__main__':
    first_scale()
    general_point()
