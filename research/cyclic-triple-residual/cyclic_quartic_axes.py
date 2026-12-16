"""Ordinary axes at the eighteen points with T=0."""
from itertools import combinations

import sympy as sp


def tests():
    x, t, q, r, b = sp.symbols('x t q r b')
    y = x**2
    field = x**3+x+1
    assert all((i**3+i+1) % 5 for i in range(5))
    s0, t0 = 1+t, x+y*t
    A = s0**2-t0**2
    D = (s0*t0)**2*(s0**2+t0**2)
    B = b+q*t+r*t**2
    E = sp.Poly(D*B**3, t).nth
    L = sp.Poly(A*s0*t0*B*t**3, t).nth
    K = sp.Poly(t**2*A**4, t).nth
    a, c = 1-x**2, 1-y**2
    for u in [a, c, a-c, x-y, sp.Poly(D, t).nth(0), sp.Poly(D, t).nth(6)]:
        assert not sp.Poly(u, x, modulus=5).rem(sp.Poly(field, x, modulus=5)).is_zero

    def solve(eqs, fixed=None):
        if fixed is None:
            fixed = {b: 1}
        variables = [v for v in (q, r, x) if v not in fixed]
        return list(sp.groebner([field] + [f.subs(fixed) for f in eqs],
                                *variables, modulus=5, order='grevlex'))

    assert solve([a*E(2)-c*E(0), a**5*E(10)-c**5*E(0),
                  a**6*E(12)-c**6*E(0)]) == [1]
    print('The four outside coefficients exclude the marked nonisotropic ratio.')

    # E proportional to L on the four missing indices, including E=0 there.
    M = sp.Matrix([[E(i), L(i)] for i in (3, 4, 8, 9)])
    minors = [M[list(pair), :].det() for pair in combinations(range(4), 2)]
    assert solve(minors) == [field, q-x-1, r-x]
    assert solve(minors, {b: 0, r: 1}) == [1]
    # B=lm has E(3) and L(4) nonzero, L(3)=0.
    print('On the four missing indices only the reduced point st remains.')

    def row(f):
        return [a**5*f(10+i)-c**5*f(i) for i in range(3)] + [f(3), f(9)]

    pe, pk, pl = row(E), row(K), row(L)
    assert pk[1] == pl[0] == pl[1] == pl[2] == 0
    assert sp.expand(pk[0] - a**5*c**4) == 0
    # Remove the K coefficient using the nonzero first projection.
    reduced = [pk[0]*pe[i] - pe[0]*pk[i] for i in range(5)]
    for fixed in ({b: 1}, {b: 0, r: 1}):
        assert solve(reduced[1:], fixed) == [1]
        assert solve([reduced[1], reduced[2],
                      reduced[3]*pl[4]-reduced[4]*pl[3]], fixed) == [1]
    # B=lm is impossible by the first projection and index 3.
    print('Both mixed sextic tests give unit ideals on the outside charts.')


if __name__ == '__main__':
    tests()
