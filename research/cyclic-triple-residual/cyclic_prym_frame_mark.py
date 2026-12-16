"""Unframed elliptic mark and quadratic source. Python 3.10+, SymPy.

Prepared with OpenAI Codex assistance.
"""


import sympy as sp


def check(expr):
    assert sp.cancel(expr) == 0


def hessian(z, v, y):
    return sp.expand(sp.hessian(z, (v, y)).det()/36)


def jacobian(z, h, v, y):
    return sp.expand((z.diff(v)*h.diff(y)-z.diff(y)*h.diff(v))/3)


def cubic():
    a, b, c, d, v, y = sp.symbols("a b c d v y")
    f = a*v**3+b*v**2*y+c*v*y**2+d*y**3
    delta = sp.discriminant(f.subs(v, 1), y)
    h = hessian(f, v, y)
    g = jacobian(f, h, v, y)
    check(g**2 + 4*h**3 + delta*f**2/27)

    # The inverse frame sends (v,y) to (S,R).
    s, t, r = a*v+b*y, c*v+d*y, a*d-b*c
    z = 9*(s**3+t**3)
    h = hessian(z, v, y)
    g = jacobian(z, h, v, y)
    check(sp.discriminant(z.subs(v, 1), y) + 27*9**4*r**6)
    check(h-81*r**2*s*t)
    check(g-729*r**3*(s**3-t**3))

    xi, slope, S, R = sp.symbols("xi slope S R")
    D = 2*h.coeff(y, 2)*xi - h.coeff(y).coeff(v)*slope
    v_old, y_old = (d*S-b*R)/r, (-c*S+a*R)/r
    vx_old = v_old*(xi*v_old+slope*y_old)
    check(D + 81*r**4*sp.diff(vx_old, S, R))
    print("cubic identity, discriminant, Hessian, Jacobian and vx pairing verified")


def elliptic():
    S, R, U, r = sp.symbols("S R U r")
    Z = 9*(S**3+R**3)
    H = 81*r**2*S*R
    G = 729*r**3*(S**3-R**3)
    delta = -27*9**4*r**6
    z = sp.cancel(108*H**3/(delta*Z**2))
    Y = (S**3-R**3)/(S**3+R**3)
    check(Y**2-1-z)
    check(z+4*S**3*R**3/(S**3+R**3)**2)
    for i, sign in ((S, -R), (R, S)):
        chi = Z*H*z.diff(i)/(3*G*z)
        check(r*chi-sign)
        X = S*R/U**2  # omit the fixed cube root of -4
        dX = X.diff(i)+X.diff(U)*U*Z.diff(i)/(3*Z)
        check(dX/Y-sign/U**2)
    check(z.diff(r))
    print("elliptic quotient, both differential coefficients and scaling verified")


if __name__ == "__main__":
    cubic()
    elliptic()
