"""Endpoint tests at exceptional points of the Fermat curve over five."""
import sympy as sp

from cyclic_quartic_planes import add, mul, power


def endpoints():
    x, t, q, r = sp.symbols('x t q r')
    # Directions (1,x),(1,x+1) over the degree-three field.
    y = x+1
    s0, t0 = 1+t, x+y*t
    D = sp.Poly((s0*t0)**2*(s0**2+t0**2), t)
    E = sp.Poly(D.as_expr()*(1+q*t+r*t**2)**3, t).nth
    a, b = 1-x*x, 1-y*y
    modulus = x**3+x+1
    assert all((i**3+i+1) % 5 for i in range(5))
    for h in (a, b, D.nth(0), D.nth(6), D.nth(4)):
        assert not sp.Poly(h, x, modulus=5).rem(sp.Poly(modulus, x, modulus=5)).is_zero
    rows = [(a**5*E(10)-b**5*E(0), a**5*E(12)-b**5*E(2)),
            (E(0)**5*E(10)-E(2)**5*E(0), E(0)**5*E(12)-E(2)**6)]
    for extra in rows:
        gb = sp.groebner([modulus, E(3), E(9), *extra], q, r, x,
                          modulus=5, order='grevlex')
        assert list(gb) == [1]
    print('Both ordinary endpoint tests are empty at the degree-three specialization.')


def points():
    def test(p):
        v, T, x, y = p
        if add(power(T, 3), mul(mul(v, x), y)):
            return False
        value = 0
        for i in p:
            value = add(value, power(i, 6))
        return value == 0

    def all_points():
        from itertools import product
        for i in range(4):
            for tail in product(range(25), repeat=3-i):
                yield (0,)*i+(1,)+tail

    pts = [p for p in all_points() if test(p)]
    boundary = [p for p in pts if p[1] == 0]
    assert (len(pts), len(boundary)) == (126, 18)
    for p in pts:
        if p[1]:
            inv = power(p[1], 23)
            assert sorted(power(mul(p[i], inv), 6) for i in (0, 2, 3)) == [1, 4, 4]
    print('126 possible fixed points over F25, including 18 at T=0.')


if __name__ == '__main__':
    endpoints()
    points()
