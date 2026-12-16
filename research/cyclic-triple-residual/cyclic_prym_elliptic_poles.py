"""Exact identities for cyclic-prym-elliptic-poles.md. Requires SymPy."""

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


s, z, X, x, dx, w, T = sp.symbols("s z X x dx w T")
c = 2 - 3*s/(2*(1+s))
H = T*(1/(s-z) + 1/(1+z))
zero((sp.diff(X**2*H.subs(s, X**3)/sp.sqrt(1+X**3), X)
      *sp.sqrt(1+X**3)/X) - (3*s*H.diff(s)+c*H).subs(s, X**3))
div_u = (2+5*z)*T/(2*(1+z))
uz = 3*z*T
zero(div_u/(s-z) + uz/(s-z)**2 + 3*s*H.diff(s) + c*H - T/(2*(1+z)))
zero(H.subs(s, -1))
zero(sp.limit(H, s, sp.oo)-T/(1+z))
print("simple moving pole primitive verified")

div_v = -3*x**2*dx/(2*(1+x**3))
factor = x*(1+x**3)
subs = {z: x**3, T: (1+x**3)*dx}
zero(factor*div_v + factor.diff(x)*dx - div_u.subs(subs))
zero(factor*(x**3).diff(x)*dx - uz.subs(subs))
zero(uz.subs(T, 1+z).subs(z, 2*(w-1)/5)*sp.Rational(5, 2)
     - sp.Rational(3, 5)*(w-1)*(2*w+3))
print("compact normalization and single rational pole verified")
