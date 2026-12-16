"""The 756 isotropic planes and the degree-two section obstruction.

Integers a+5*b represent a+b*sqrt(2) at five. No extension-field
package is needed. Arrays in the enumeration use the same encoding.
"""
from collections import Counter
from itertools import combinations
from math import comb

import numpy as np
import sympy as sp


def add(x, y):
    return (x % 5+y % 5) % 5+5*((x//5+y//5) % 5)


def mul(x, y):
    return (x % 5*(y % 5)+2*(x//5)*(y//5)) % 5+5*((x % 5*(y//5)+(x//5)*(y % 5)) % 5)


def power(x, n):
    a = 1
    for _ in range(n):
        a = mul(a, x)
    return a


def hermitian(v, w):
    value = 0
    for a, b in zip(v, w):
        value = add(value, mul(a % 5+5*((-(a//5)) % 5), b))
    return value


def planes():
    for i, j in combinations(range(4), 2):
        free = [(r, k) for r, pivot in enumerate((i, j)) for k in range(pivot+1, 4) if k != j]
        t = np.arange(25**len(free), dtype=np.int32)
        matrices = np.zeros((2, 4, len(t)), dtype=np.int32)
        matrices[0, i] = matrices[1, j] = 1
        for r, k in free:
            matrices[r, k] = t % 25
            t = t//25
        e, f = matrices
        keep = (hermitian(e, e) == 0) & (hermitian(f, f) == 0) & (hermitian(e, f) == 0)
        for rows in matrices[:, :, keep].transpose(2, 0, 1):
            yield tuple(tuple(map(int, v)) for v in rows)


def form(e, f, slots):
    row = [1]
    for i in slots:
        row = [add(mul(e[i], a), mul(f[i], b)) for a, b in zip(row+[0], [0]+row)]
    return row


def data(e, f):
    mixed = form(e, f, (0, 1, 1, 1, 2, 3))
    coeff = []
    for i in (2, 3, 4):
        value = mul(3, mixed[i])
        for x, y in zip(e, f):
            value = add(value, mul(comb(6, i)//5, mul(power(x, 6-i), power(y, i))))
        coeff.append(value)
    ell = [add(x, y) for x, y in zip(form(e, f, (0, 2, 3)), form(e, f, (1, 1, 1)))]
    return [coeff[0], mul(3, coeff[1]), coeff[2]], ell


def common(p, q):
    """Degree of the homogeneous gcd, including the point at infinity."""
    def trim(v):
        while v and v[-1] == 0:
            v.pop()
        return v

    a, b = trim(p[:]), trim(q[:])
    infinity = min(len(p)-len(a), len(q)-len(b))
    while b:
        while len(a) >= len(b):
            factor = mul(4, mul(a[-1], power(b[-1], 23)))
            for i, x in enumerate(b):
                j = len(a)-len(b)+i
                a[j] = add(a[j], mul(factor, x))
            trim(a)
        a, b = b, a
    return infinity+len(a)-1


def census():
    counts = Counter()
    for e, f in planes():
        h, ell = data(e, f)
        assert any(h) and any(ell)
        dx = [mul(3-i, ell[i]) for i in range(3)]
        dy = [mul(i+1, ell[i+1]) for i in range(3)]
        assert common(dx, dy) == 0
        rank = 1 if power(h[1], 2) == mul(4, mul(h[0], h[2])) else 2
        counts[rank, common(h, ell)] += 1
    assert counts == {(2, 0): 648, (1, 1): 108}
    print('Counts by rank and degree of common factor:', counts)


def transformation():
    # Identity of the three central coefficients under basis change.
    x, a, b, c, d, i, j, k = sp.symbols('x a b c d i j k')
    u, v = a+b*x, c+d*x
    prod = sp.Poly(u**2*v**2*(i*u**2+j*u*v+k*v**2), x)
    diff = (prod.nth(2)+3*prod.nth(3)*x+prod.nth(4)*x**2
            -(a*d-b*c)**2*(i*u**2+3*j*u*v+k*v**2))
    assert sp.Poly(diff, x, a, b, c, d, i, j, k, modulus=5).is_zero
    print('Central coefficient transformation verified.')


def odd_test():
    # Linear coordinates l,m with s=m and t=l+m. Set l=1 and m=x.
    x, a, b, c = sp.symbols('x a b c')
    s, t = x, 1+x
    expr = sp.Poly(s**2*t**2*(s**2+t**2)*(a+b*x+c*x**2)**3, x)
    odd = [expr.nth(i) for i in (3, 5, 7, 9)]
    for variable in (a, b, c):
        others = [v for v in (a, b, c) if v != variable]
        basis = sp.groebner([e.subs(variable, 1) for e in odd], *others, modulus=5)
        assert list(basis) == [1]
    print('The four odd coefficients have empty projective zero set on the test plane.')


def coefficient_test():
    """Covariant for an evaluation in the radical and two special fibers."""
    a, b, c, x, y, w, u = sp.symbols('a b c x y w u')
    F = x**2*(1+x**2)*(a+b*x+c*x**2)**3
    point = sp.Poly(F.subs(x, 1+x), x).nth(3)
    conic = a**2-a*c+c**2+2*b*(a+c)-2*b**2
    assert sp.Poly(point-(c-a)*conic, a, b, c, modulus=5).is_zero
    assert sp.hessian(conic, (a, b, c)).det() % 5
    for a0, b0, c0 in ((1, 0, 1), (1, 2, 3)):
        sample = sp.Poly(F.subs({a: a0, b: b0, c: c0}), x)
        j = [sp.binomial(i, 3)*sample.nth(i) for i in (3, 4, 8, 9)]
        assert (j[0]*j[3]-j[1]*j[2]) % 5
        assert point.subs({a: a0, b: b0, c: c0}) % 5 == 0
        # Axes (1,x),(1,y), or (1,x),(0,1). Exchange is immaterial.
        for finite in (True, False):
            s, t = (1+u, x+y*u) if finite else (1, x+u)
            coeff = sp.Poly(s**2*t**2*(s**2+t**2)*(a0*s**2+b0*s*t+c0*t**2)**3, u)
            d = coeff.nth
            k, h = ((y-1)**2 if finite else 1), (1-x)**2
            equations = [d(i) for i in (3, 5, 7, 9)]+[k*d(4)-h*d(6), k*d(6)-h*d(8)]
            if finite:
                equations.append((y-x)*w-1)
            variables = (x, y, w) if finite else (x,)
            gb = sp.groebner(equations, *variables, modulus=5, order='grevlex')
            assert list(gb) == [1]
    print('Both components of the marked derivative condition pass the finite direction test.')


def equal_evaluations():
    """When the two marked evaluations coincide, test the rank-one condition."""
    x, a, b, c, r, w = sp.symbols('x a b c r w')
    s, t = 1+r*x, x+r
    d = sp.Poly(s**2*t**2*(s**2+t**2)*(a+b*x+c*x**2)**3, x).nth
    equations = [d(i) for i in (3, 5, 7, 9)]+[d(4)*d(8)-d(6)**2]
    # The chart c=1 is covered by a=1 after exchanging the two axes.
    for fixed, variables in ((a, (b, c, r, w)), (b, (a, c, r, w))):
        system = [p.subs(fixed, 1) for p in equations]+[w*(r**2-1)-1]
        basis = sp.groebner(system, *variables, modulus=5, order='grevlex')
        assert list(basis) == [1] or basis.is_zero_dimensional
    print('Equal evaluations give at most finitely many plane and quadratic pairs.')


if __name__ == '__main__':
    census()
    transformation()
    odd_test()
    coefficient_test()
    equal_evaluations()
