"""Finite arithmetic in the positive normal construction and contact bound.

Run without -O. Prepared with OpenAI Codex assistance.
"""
from math import comb

import sympy as sp


def split_quadric():
    r, t, B, C, u, x, w = sp.symbols("r t B C u x w")
    a = 1/r - t**2
    s1, s2 = r, r**3
    q = sp.expand((u+B*x+t*w)*(u+C*x-t*w))
    q0 = u**2 - w**2/r + (B+C)*u*x + a*(w-s1*x)*(w-s2*x)
    diff = q-q0 - (B*C-a*s1*s2)*x**2 - (t*(C-B)+a*(s1+s2))*x*w
    assert sp.expand(diff) == 0
    # Eliminate C. A linear root B of this equation would have to vanish
    # both at 0 and at t^2=1/r.
    equation = t*B**2 - a*(s1+s2)*B - t*a*s1*s2
    assert sp.simplify(equation.subs(t, 0)+(1+r**2)*B) == 0
    assert sp.simplify(equation.subs(t, sp.sqrt(1/r))) == sp.sqrt(1/r)*B**2
    assert sp.rem(r**4-r**2+1, 1+r**2, r) == 3
    assert sp.expand((C+B)**2 - ((C-B)**2+4*B*C)) == 0


def orders(n):
    d = 6*n-2
    square = 6*n**2-4*n-6
    g = (square+2*d)//2+1
    assert g == 3*n**2+4*n-4 and d-2 >= 16
    for m in range(1, g-1):
        for i in range(m+1):
            e, k = abs(m-2*i), i+1
            # h^0(e*a+k*p) <= e for e>0. Impose e zeros at another point.
            if e:
                assert max(1, e+k+1-g) <= e
            else:
                assert i*2 == m and k <= g and 2+i <= g
    print("n d g free through", n, d, g, g-2)
    return d, g


def bound(d, g):
    e = 8*d**3//3+1
    N = d*e
    h = comb(e+5, 5)-comb(e-1, 5)
    assert h == (e**4+15*e**2+8)//4
    total = (N+1)*(N+2)*(4*N+3)//6
    assert h > total
    b = 6*e*(6*e-1)
    J = b*(b-1)+1
    assert J > 2*N+1
    print("degree, excess, contact length", e, h-total, J)
    # After this order the choices are unique if they exist.
    print("last possible free order", 2*(2*g-3))


def inequalities():
    for n in range(41):
        total = sum((j+1)*(1+n-(j+1)//2) for j in range(2*n+1))
        assert total == (n+1)*(n+2)*(4*n+3)//6
    i, j = sp.symbols("i j")
    b = 6*i*(6*i-1)
    p = sp.Poly((b*(b-1)).subs(i, i+1), i)
    # Superadditivity by checking the divided cross difference.
    f = sp.expand(b*(b-1))
    diff = sp.cancel((f.subs(i, i+j)-f-f.subs(i, j))/(i*j))
    assert all(c > 0 for c in sp.Poly(diff.subs({i: i+1, j: j+1}), i, j).coeffs())
    assert all(c > 0 for c in p.coeffs())
    # Exponents in the separation estimate for roots of multiplicities i,j.
    assert all(c > 0 for c in sp.Poly(
        (2*i*j-i-j).subs({i: i+1, j: j+1}), i, j).coeffs())


if __name__ == "__main__":
    split_quadric()
    inequalities()
    for size in (6, 10):
        bound(*orders(size))
