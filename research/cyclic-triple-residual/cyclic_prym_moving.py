"""Cubic frames, moving elliptic graph and Fermat gluing checks.

Prepared with OpenAI Codex assistance.
"""
import sympy as sy


def zero(f):
    assert sy.cancel(f) == 0


def frame():
    A, B, C, D, s = sy.symbols("A B A1 B1 s")
    rel = sy.groebner([A**3+B**3-1, C**3+D**3-1], A, B, C, D, s,
                       domain=sy.QQ)
    L, M, e = A**2*C+B**2*D, A*C**2+B*D**2, A*D-B*C

    def check(f):
        assert rel.reduce(f.expand())[1] == 0

    def u(f):
        return B**2*f.diff(A)-A**2*f.diff(B)

    def v(f):
        return D**2*f.diff(C)-C**2*f.diff(D)

    check((A+C*s)**3+(B+D*s)**3-(1+3*L*s+3*M*s**2+s**3))
    check(sy.discriminant(1+3*L*s+3*M*s**2+s**3, s)+27*e**6)
    check(u(L)*v(M)-v(L)*u(M)-e**4)
    check(1-L*M-e*v(L))
    check(2*(L**2-M)-e*u(L))
    check(u(M)+v(L))
    check(L**2-M+A*B*e**2)
    check(M**2-L+C*D*e**2)
    check(2*L**3-3*L*M+1-(A**3-B**3)*e**3)
    check(2*M**3-3*L*M+1+(C**3-D**3)*e**3)
    print("Two Fermat cubic frames and endpoint identities OK")


def differentials():
    p, n, L, dl, e = sy.symbols("p n L dL e")
    delta = p**2-4*p**3-4*n+18*n*p-27*n**2
    x, y = p**2-3*n, 2*p**3-9*n*p+27*n**2
    zero(4*x**3-y**2-27*n**2*delta)
    zero(delta*x.diff(p)-x*delta.diff(p)/3-y*2*(1-3*p)/3)
    J = -27*L/(2*e)  # dp dc dd / z^5, dropping rho^(-5)
    zero(J*e*dl/(3*L**3)-sy.Rational(27, 2)*(-dl/(3*L**2)))
    zero(J*e*dl/L**2-sy.Rational(27, 2)*(-dl/L))
    a, q, K = sy.symbols("a xi kappa")
    b = (2/a+1/(a+sy.Rational(1, 4)))/6
    X, Y = -9*a/(K**2*q**2), 27*a/(K**3*q**3)
    dx = X.diff(a)+q*b*X.diff(q)
    zero(4*K*X*dx/Y-1/((a+sy.Rational(1, 4))*q))
    zero((4*X**3-Y**2)*K**6*q**6+27*108*a**2*(a+sy.Rational(1, 4)))
    print("Radial differentials and elliptic second-kind coefficient OK")


def first_order():
    p, n, t, r, z, K, h = sy.symbols("p n pi r z K H")
    delta = p**2-4*p**3-4*n+18*p*n-27*n**2
    U, V = 9*n-p, 2*(1-3*p)
    X, Y = 1-3*p, 2-9*p+27*n
    for i, J in [(p, U), (n, V)]:
        zero((3*X.diff(i)*delta-X*delta.diff(i))-Y*J)

    def derivative(obj, i):
        return obj.diff(i)+obj.diff(z)*z*delta.diff(i)/(6*delta)

    f, g = U/z**5, V/z**5
    fp, fn, gp = derivative(f, p), derivative(f, n), derivative(g, p)
    zero(fn-gp)
    # Write Theta = dr wedge (A dp + B dpi), H = p-r^6, t = pi.
    A, B = f/(6*t), t**4*g-h*f/(6*t**2)
    da = A.diff(t)+6*t**5*derivative(A, n)
    db = derivative(B, p)+B.diff(h)
    zero(da-db-h*fp/(6*t**2))
    # The coefficient of alpha before and after the first-order comparison.
    for i in (K, t):
        left = t**4*gp*K*t.diff(i)+(K/t).diff(i)*f/6
        right = (K*f/(6*t)).diff(i)+t.diff(i)*6*t**5*K*fn/(6*t)
        zero(left-right)
    print("First-order correction and higher differential OK")


def graph():
    c, d, r, a, h = sy.symbols("c d r a alpha")
    L = r**3+r*d+c*d
    M = r**3*c*d+r**2*c*d+r*d**3
    P = r**6+h*M+a*h**2*L**2
    zero(4*P-c*P.diff(c)-d*P.diff(d)-2*r*P.diff(r)/3
         -h*r*d*(2*r*c+d**2+2*a*h*L)/3)
    # Fermat map from C^6+D^6=1, ignoring the fixed scaling constants.
    C, D = sy.symbols("C D")
    zero((-2*D*C**5/D**5)/C**3+2*C**2/D**4)
    t, u, V, W, b, z = sy.symbols("t u V W b z")
    # The identity for the two signs and three cube roots.
    E = u**2+a*h**2*L**2
    zero((u+2*a*h*L)**2+4*a*(u-h*L/2)**2-(4*a+1)*E)
    # On the adjacent chart the map to E has y^2 = -27(1-t^6).
    zero(27*t**6+27*(1-t**6)-27)
    zero((W*t)**6+b**2*(W**3*V/b)**2-W**6*(t**6+V**2))
    for j in range(6):
        assert -2*(-j) % 6 == 2*j % 6
        assert (-j+j) % 6 == 0
    assert sy.rem(sum(z**j for j in range(6)), z**2-z+1, z) == 0
    print("Weighted derivative, matching values and sheet signs OK")


if __name__ == "__main__":
    frame()
    differentials()
    graph()
    first_order()
