"""Algebraic motions for the wave equation with one closure left.

Python 3.10+, SymPy. Prepared with OpenAI Codex assistance.
"""
import sympy as s


A, B, C, t, v = s.symbols("A B C t v")
S = 4*A**3 + 27
K = 8*A*C - 3*B**2
w = -8*A*C/(3*B**2)
p0 = -S
I = A**2 + 3*B*v
J = 2*A**3 + 9*A*B*v + 27*(v**6+C*v**2+1)
p = ((4*I**3-J**2)/27).expand()
H = I*(2*I*J.diff(v)-3*I.diff(v)*J)
variables = (A, B, C)
X = s.Matrix([0, -2*A/3, -B/3])
E = s.Matrix([0, 3*B, 4*C])
U = s.Matrix([2*A, 3*B, 4*C])
T = s.Matrix([12*C/B, 0, 0])
e_a, e_b, e_c = s.eye(3).columnspace()


def check(f):
    assert s.cancel(f) == 0


def apply(r, f):
    return sum(b*f.diff(x) for b, x in zip(r, variables))


def div(r):
    return sum(b.diff(x) for b, x in zip(r, variables))


def stationary(n, mu, lam, c):
    a = -S*K/(12*A*B*C)
    b = -5*A*K/(6*C)
    d = -B*K/(3*C)
    R = n*s.Matrix([a, b, d])-mu*X+6*(c-lam)*e_c
    return R, n*T-c*U


def zero(r):
    return (p*apply(r, p0)/p0-apply(r, p))/v


def infinity(r):
    return v*apply(r, p)


def matching():
    mu, lam, c = s.symbols("mu lam c")
    n = w*lam*t
    r, q = stationary(n, mu, lam, c)
    y = mu*(X+t*e_a)+lam*(6*e_c-2*A*t*X+t*t*E)
    check(apply(y, p).subs(v, t)+lam*t**3*p.diff(v).subs(v, t)-12*lam*t**2*p.subs(v, t))
    moving = (12*lam*t**2*p-apply(y, p)-lam*t**3*p.diff(v))/(v-t)
    u = -A*K*n/(12*B*C)+lam*t*t-n*v+c*v**2
    check(zero(r)+infinity(q)+moving-6*n*p+6*u.diff(v)*p-u*p.diff(v)+K*n*H/(162*B*C))
    print("Moving and stationary polynomial identity")

    # Clear the zero-mark denominator before specializing.
    exact = [6*(v**i).diff(v)*p-v**i*p.diff(v) for i in range(3)]
    vectors = s.eye(3).columnspace()
    columns = [zero(r) for r in vectors]+[infinity(r) for r in vectors]+exact+[H, p]
    cols = [s.Poly(s.cancel(f).subs({A: 1, B: 2, C: 3}), v) for f in columns]
    mat = s.Matrix(13, len(cols), lambda j, i: cols[i].nth(j))
    assert (mat[:, :-1].rank(), mat.rank()) == (9, 10)
    print("Stationary ranks 9 and 10")


def motions():
    # Coefficients of t^i after substituting dt = t times logarithmic velocity.
    da, db, dc, r = s.symbols("da db dc r")
    dt = s.Matrix([da, db, dc])
    lam = (X+t*e_a).dot(dt)*t**(-8)
    mu = t**(-6)-(6*e_c-2*A*t*X+t*t*E).dot(dt)*t**(-8)
    g = -2/(7*t**7)
    h = -t**(-6)
    for expr, odd, even in (
        (lam, -7*g*da, 0),
        (t*lam, -7*g*X.dot(dt), -6*h*da),
        (mu, -14*A*g*X.dot(dt), 6*h*(E.dot(dt)-1)),
    ):
        check(expr-expr.subs(t, -t)-odd)
        summed = sum(expr.subs(t, r**i*t) for i in range(6))
        poly = s.cancel((summed-even)*r**40)
        check(s.rem(s.fraction(poly)[0], r**2-r+1, r))
    print("The two signed sums give the three required moments")


def divergence():
    f = s.Function("f")(*variables)
    check(div((apply(U, f)+8*f)*T-apply(T, f)*U))
    g = apply(U, f.diff(C, 2))+7*f.diff(C, 2)
    ell = apply(X, apply(U, f)-f)
    L = apply(X, g)
    check(L-ell.diff(C, 2))
    a = 2*S*K/(9*B**3)
    b = 20*A**2*K/(9*B**2)+4*A**2/3
    r, _ = stationary(w*L, 2*A*L, g.diff(A), s.Function("c")(*variables))
    y = s.Matrix([u*ell.diff(C)-u.diff(C)*ell for u in (a, b, 0*A)])
    for j in (0, 1):
        check(r[j]-y[j].diff(C))
    check(div(r)-2*A**2*r[0]/S-(div(y)-2*A**2*y[0]/S+r[2]).diff(C))
    print("Infinity closure and the single C derivative")


def obstruction():
    z, a = s.symbols("z a")
    k = s.Rational(5, 7)
    R = (400*a*a+1739*a+196)/(a*(1+4*a))
    d = s.Rational(36, 7)
    t0 = z*z+4*k-4
    check(R.subs(a, -1/t0)-1179+196*z*z-3420/(z*z-d))
    # Divide by the differential dz/(z^(2/3)*(z^2-d)^(5/6)).
    def derivative(f):
        return f.diff(z)-f*(2/(3*z)+5*z/(3*(z*z-d)))

    check(R.subs(a, -1/t0)-143+294*derivative(z*(z*z-d))+399*derivative(z))
    check(apply(U, A*B**2/C**2))
    check(apply(T, A*B**2/C**2)-12*B/C)
    print("Residual multiple 143")


if __name__ == "__main__":
    matching()
    motions()
    divergence()
    obstruction()
