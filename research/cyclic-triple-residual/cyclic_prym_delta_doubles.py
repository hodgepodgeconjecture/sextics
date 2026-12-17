"""Double roots through two sets of endpoints. Prepared with OpenAI Codex assistance."""
import sympy as sp
from cyclic_prym_root_lines import check_input, equation

k = sp.Rational(5, 7)
u, x, p, q, t, rho = sp.symbols("u x p q t rho")


def mod_rho(f):
    return sp.rem(sp.expand(f), rho**6+1, rho)


def Q(a, b, c):
    return k*c*(a+b)


def H(a, b, c):
    return k*a*c*(a*b+c*c)


def coprime(f, g):
    assert sp.gcd(sp.Poly(f, u, x, domain="QQ"), sp.Poly(g, u, x, domain="QQ")).is_one


def vx():
    y = sp.symbols("y")
    f = equation((u*t, 1, rho, y*t, x*t), p*t**2+q*t**3, k)
    expected = (k*rho*y*p*t**3+(p**2+k*rho*y*(u**3+q))*t**4
                + (k*u*x*y*(rho*u*x+y*y)+p*(2*q+k*(u**3+u*x*y)))*t**5
                + (u**6+x**6+y**6+q*q+k*(u**3+u*x*y)*q)*t**6)
    assert mod_rho(f-expected) == 0
    last = (2-k)*u**6+x**6+1-k*u**4*x
    sub = f.subs({y: 1, p: 0, q: -u**3})
    assert mod_rho(sub-last*t**6-k*u*x*(rho*u*x+1)*t**5) == 0
    coprime(last, u*x*((u*x)**6+1))
    print("vx, finitely many lines off y=0")


def vw():
    y = sp.symbols("y")
    a = -rho**5*u
    f = equation((a*t, 1, x*t, y*t, rho), p*t**2+q*t**3, k)
    Q0 = Q(u, x, y)
    H0 = H(u, x, y)
    A, R = a**3*k, a**3*k*x*y
    expected = ((p*p+p*Q0+H0)*t**4+((2*p+Q0)*q+A*p+R)*t**5
                + (q*q+A*q-u**6+x**6+y**6)*t**6)
    assert mod_rho(f-expected) == 0
    assert mod_rho(rho*a-u) == 0
    B, C = Q(u, x, 1)**2-4*H(u, x, 1), k*u**3*(Q(u, x, 1)-2*x)
    D = (4-k*k)*u**6-4*(x**6+1)
    G = sp.expand(B*D+C*C)
    coprime(B, C)
    coprime(G, sp.diff(G, x))
    coprime(G, H(u, x, 1))

    # Keep the two low equations on a moving line, the last three at its center.
    U, V, Y, h, l, z = sp.symbols("U V Y h l z")
    moving = equation((-rho**5*U+a*t, 1, V+x*t, Y+t, rho+h+l*t), z+p*t*t+q*t**3, k)
    F = sp.Poly(mod_rho(moving), t)
    variables = [U, V, Y, h, l, z]
    center = {s: 0 for s in variables}
    low = sp.Matrix([F.nth(i) for i in range(4)])
    A0 = low.jacobian(variables).subs(center)
    assert A0[:2, :] == sp.Matrix([[0, 0, 0, 6*rho**5, 0, 0], [0, 0, 0, 0, 6*rho**5, 0]])
    assert A0[2, :] == sp.Matrix([[0, 0, 0, 0, 0, 2*p+Q(u, x, 1)]])
    g = sp.expand(H(U+t*u, V+t*x, Y+t)+p*t*t*Q(U+t*u, V+t*x, Y+t))
    L = sp.Matrix([g.coeff(t, 3).coeff(s) for s in [U, V, Y]])
    N = sp.hessian(g.coeff(t, 2), (U, V, Y))
    assert A0[3, :3] == L.T
    assert sp.hessian(F.nth(2), (U, V, Y)).subs(center) == N
    border = N.row_join(L).col_join(L.T.row_join(sp.Matrix([[0]]))).det()
    test = sp.resultant(p*p+Q(u, x, 1)*p+H(u, x, 1), border, p)
    assert sp.total_degree(G) == 9 and sp.total_degree(test) == 16
    coprime(G, test)
    print("vw, degrees 9 and 16, four gcds one")


if __name__ == "__main__":
    check_input()
    vx()
    vw()
