"""Section tests for the pair cover. See cyclic-quartic-sections.md."""
import sympy as sp

from sympy.polys.rings import ring

from norm_global_bad_locus import k


def degree_one():
    s, t, r, h, g, beta, b, d = sp.symbols('s t r h g beta b d')
    U = sp.Symbol('U')
    # L=k(s^2-t^2)J and R=rst. Clear the two quadratics over the point.
    L = k*(s**2-t**2)*g
    a = s/t
    q = L/(a-1/a)
    M = (s*t)**2*(r**3*(s**2+t**2)-k**2*g**2)
    assert sp.cancel(M-(a+1/a)*(r*s*t)**3+q**2) == 0
    assert sp.cancel((U**2+a*q*U+a*(r*s*t)**3).subs(U, s**2*h)
                     -s**4*(h**2+k*g*h+r**3*t**2)) == 0

    # The collapsed chart, b=s+beta*t, d=t.
    A = (b-beta*d)*d
    B = (b-beta*d)**2+d**2
    H = (b-beta*d)**2-d**2
    assert sp.expand(H).coeff(d, 2) == beta**2-1
    f = sp.Poly(h*A*b**4-g*A**2*B, d)
    assert sp.expand(f.nth(2)+(beta*h+g)*b**4) == 0
    assert f.nth(3) == 4*beta*g*b**3
    assert sp.expand(f.nth(6)+beta**2*(beta**2+1)*g) == 0
    # Intermediate coefficients of the pure powers.
    assert [sp.binomial(6, i) % 5 for i in range(7)] == [1, 1, 0, 0, 0, 1, 1]
    print('Section identity, incidence quadratic and collapsed coefficients verified.')


def tangent():
    a, b, c = sp.symbols('a b c')
    e1, e2, e3 = a+b+c, a*b+b*c+c*a, a*b*c
    w = b-c, c-a, a-b
    assert sp.expand(sum(w)) == 0
    assert sp.expand(sum(x*y for x, y in zip((a, b, c), w))) == 0
    fifth = sum(x*y**5 for x, y in zip((a, b, c), w))
    vand = (a-b)*(a-c)*(b-c)
    test = fifth+vand*(e1**3-2*e1*e2+e3)
    assert sp.Poly(test, a, b, c, modulus=5).is_zero
    j, k0, l = sp.symbols('j k0 l')
    assert (j**3-2*j*k0+l).subs({j: -1, l: 1}) == 2*k0
    print('The fifth coefficient on the tangent is minus twice Vandermonde times e2.')


def degree_two():
    a, b, c, t = sp.symbols('a b c t')
    p = sp.Poly(t**2*(1+t**2)*(a+b*t+c*t**2)**3, t)
    eq = [p.nth(i) for i in (3, 4, 8, 9)]
    for variable, others, expected in ((a, (b, c), [1]), (b, (a, c), [a, c]), (c, (a, b), [1])):
        basis = sp.groebner([g.subs(variable, 1) for g in eq], *others, modulus=5)
        assert list(basis) == expected
    assert p.as_expr().subs({a: 0, c: 0}).expand() == b**3*t**5+b**3*t**7
    print('At degree two every reduction has projected row rank at most two.')


def nonzero_middle():
    """Exclude a surface over the nonzero middle coefficient.

    At one point of the smooth Fermat surface, take every direction in
    its tangent plane modulo the point. Check the two homogeneous forms
    in that direction have no common projective zero.
    """
    field, r, t = ring('r,t', sp.GF(5))
    modulus = r**3+r+1
    assert all((i**3+i+1) % 5 for i in range(5))

    def trim(x):
        return x.rem(modulus)

    def power(x, n):
        return trim(x**n)

    def dot(p, q):
        return trim(sum(x*y for x, y in zip(p, q)))

    def fifth(p):
        return [power(x, 5) for x in p]

    def fermat(p):
        return dot(fifth(p), p)

    p = [field.one, field.one, r**2, 4*r**2+2*r+4]
    assert fermat(p) == 0
    _, h, x, y = fifth(p)
    n = [field.zero, field.one, t, trim(-(h+t*x)*power(y, 123))]
    assert dot(fifth(p), n) == 0
    d0 = dot(fifth(n), p)
    q = [trim(d0*i-fermat(n)*j) for i, j in zip(n, p)]
    assert fermat(q) == 0 and dot(fifth(p), q) == 0

    def coeff(indices, degree):
        # Coefficient in the product of the indicated slots of p+u*q.
        out = [field.one]
        for i in indices:
            out = [trim(a*p[i]+b*q[i]) for a, b in zip(out+[0], [0]+out)]
        return out[degree]

    a, b, c, d = [coeff((1, 1, 1), j)+coeff((0, 2, 3), j) for j in range(4)]
    G = trim(a*d-b*c)
    e = 4*sum(power(i*j, 3) for i, j in zip(p, q))+3*coeff((0, 1, 1, 1, 2, 3), 3)
    m = 3*(coeff((0, 3, 3, 3), 1)+coeff((1, 1, 1, 3), 1))
    D = dot(fifth(q), p)
    H = trim(c*power(D, 2)*power(m, 6)+4*a*power(e, 6))
    assert G.degree(t) == 18 and H.degree(t) == 108
    gb = sp.groebner([modulus.as_expr(), G.as_expr(), H.as_expr()],
                     t.as_expr(), r.as_expr(), modulus=5)
    assert list(gb) == [1]
    print('At nonzero middle coefficient the tangent forms have degrees 18 and 108 and no common zero.')


if __name__ == '__main__':
    degree_one()
    tangent()
    degree_two()
    nonzero_middle()
