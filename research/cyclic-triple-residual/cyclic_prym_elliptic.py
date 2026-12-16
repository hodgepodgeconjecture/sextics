"""Four elliptic factors, the cubic inverse and the marked quartics.

Standalone exact checks over the rationals. Prepared with OpenAI Codex assistance.
"""
import sympy as sp


def discr(p, n):
    return p**2 - 4*p**3 - 4*n + 18*n*p - 27*n**2


def factors():
    p, n, q = sp.symbols("p n q")
    D = discr(p, n)
    A, B = 1-3*p, 2-9*p+27*n
    H, K = p**2-3*n, 2*p**3-9*n*p+27*n**2
    assert sp.expand(4*A**3-B**2-27*D) == 0
    assert sp.expand(4*H**3-K**2-27*n**2*D) == 0
    L = sp.Matrix([[9*n-p, 2*A], [2*A, (4*p**2-p-3*n)/n]])
    for j, b in enumerate((p, n)):
        assert sp.cancel(3*D*A.diff(b)-A*D.diff(b)-B*L[0, j]) == 0
        assert sp.cancel(3*D*H.diff(b)-H*(D.diff(b)+2*D*n.diff(b)/n)-K*L[1, j]) == 0
    assert sp.cancel(n*L.det()-D) == 0
    assert sp.expand(K-n*B-2*(p**3-n)) == 0
    assert sp.expand(K+n*B-2*(p**3-9*n*p+n+27*n**2)) == 0
    assert sp.expand(discr(q, q**3)-q**2*(1-3*q)**3*(1+q)) == 0
    t = -q-3*q**2
    assert sp.expand(discr(t, q**3)-q**2*(1+3*q+9*q**2)**2) == 0
    assert sp.expand(sp.resultant(q**3-n, p+q+3*q**2, q) - (p**3-9*n*p+n+27*n**2)) == 0
    for t in (q, t):
        assert sp.expand((H-q**2*A).subs({p: t, n: q**3})) == 0
    a, xi = sp.symbols("a xi")
    x, y = a/xi**2, a/(2*xi**3)
    assert sp.cancel((xi**6*(x**3+y**2))-a**2*(a+sp.Rational(1, 4))) == 0
    dx = x.diff(a) + x.diff(xi)*xi*(2/a+1/(a+sp.Rational(1, 4)))/6
    assert sp.cancel(6*dx/y - xi/(a*(a+sp.Rational(1, 4)))) == 0
    print("Two cubic invariants, differential determinant, two diagonal graphs")


def inverse():
    X, U, V, tau = sp.symbols("X U V tau")
    Y3 = X**3 - 3*U*X + V
    A = U*X**2 - V*X + U**2
    B = -2*U**3 + 6*U**2*X**2 - 3*U*V*X + V**2 - V*X**3
    assert sp.expand((X**2-U)**2-X*Y3-A) == 0
    assert sp.expand(2*(X**2-U)**3 - 3*X*(X**2-U)*Y3 + Y3**2-B) == 0
    assert sp.expand(A.diff(X)*Y3 - 2*A*Y3.diff(X)/3+B) == 0
    assert sp.expand(4*A**3-B**2-(4*U**3-V**2)*Y3**2) == 0
    # tau^2 = V^2-4U^3 = -27 on the fixed elliptic curve.
    eq = tau**2-V**2+4*U**3
    W, T = 2*U*X-V-tau, 2*U*X-V+tau
    assert sp.rem(W*T-4*U*A, eq, tau) == 0
    assert sp.rem((tau-V)*W**3-8*U**3*(B+tau*Y3), eq, tau) == 0
    assert sp.rem((-tau-V)*T**3-8*U**3*(B-tau*Y3), eq, tau) == 0
    print("Cyclic cubic inverse and the fiber differential")



def diagonal():
    p, q, X, Y, U, omega = sp.symbols("p q X Y U omega")
    n = q**3
    D = discr(p, n)
    A, B = 1-3*p, 2-9*p+27*n
    H, K = p**2-3*n, 2*p**3-9*n*p+27*n**2
    S = q+3*q**2
    Q = q*(1+3*q+9*q**2)
    L, M = p+S, (1+6*q)*p+6*q**2+9*q**3
    assert sp.expand(M-(1+6*q)*L+Q) == 0
    assert sp.expand(M**2-4*L**3-D) == 0
    slope = sp.factor((K/q**3-B)/(H/q**2-A))
    u = sp.factor(slope**2/4 - A-H/q**2)
    v = sp.factor(slope*(A-u)-B)
    assert sp.cancel(u-(L**3+D)/L**2) == 0
    assert sp.cancel(v+M*(L**3-2*D)/L**3) == 0
    la = 1-omega
    tau = 3*(1+2*omega)
    for f in (la**3+tau, tau**2+27, la**2*(1+omega)-3,
              -la**3+2*la**2-3):
        assert sp.rem(f, omega**2+omega+1, omega) == 0
    G = X**2+X*Y+Y**2
    sub = {p: (X**2-U)/(3*X**2), q: Y/(3*X)}
    assert sp.cancel(U+3*X**2*L.subs(sub)-G) == 0
    assert sp.cancel(X**3*B.subs(sub)-(3*U-G)*X-G*Y) == 0
    assert sp.cancel(3*X**3*M.subs(sub)-(G-U)*X-(G-2*U)*Y) == 0
    print("Diagonal elliptic sum and birational inverse")
    m, ell, T = sp.symbols("m ell T")
    p0 = (m-S*T**2)/(1+T**2)
    cubic = Q*T**3-M.subs(p, m)*T+ell*L.subs(p, m)
    assert sp.cancel((1+T**2)*(T*M-ell*L).subs(p, p0)+cubic) == 0
    assert sp.cancel((p-m+T**2*L).subs(p, p0)) == 0
    assert sp.cancel(-L**3/M**2 + sp.Rational(1, 4)-D/(4*M**2)) == 0
    print("Rationally split support and its depressed cubic")



def quartic():
    t, alpha, beta, M = sp.symbols("t alpha beta M")
    E = t**2+t+1
    e = t*(t+1)
    j = (t-1)*(t+2)*(2*t+1)
    n = e**2/(4*E**3)
    U, V = (2*t+1)**3, (t-1)**3*(t+1)
    P = [e*(t**2+t+4)/(4*E**2),
         (t+1)*(4*t**2+t+1)/(4*E**2),
         -t*(4*t**2+7*t+4)/(4*E**2)]
    for p in P:
        assert sp.cancel(discr(p, n)) == 0
    assert sp.cancel(4*E**2*(P[0]-P[1])-V) == 0
    assert sp.cancel(4*E**2*(P[1]-P[2])-U) == 0
    N = sp.expand(alpha*U-beta*V)
    H = sp.expand(3*N.diff(t)**2-4*N*N.diff(t, 2))
    G = sp.expand(N*H.diff(t)-H*N.diff(t))
    A = alpha*beta*(alpha+beta)
    assert sp.expand(sp.discriminant(N, t)+314928*A**2) == 0
    assert sp.expand(G**2-H**3/3-62208*A*N**3) == 0
    # Equivalent marked homogeneous identities, with one choice of scale.
    sub = {alpha: sp.factor((P[2]-M)*(P[0]-P[1])),
           beta: sp.factor((P[0]-M)*(P[1]-P[2]))}
    def at(f):
        return sp.factor(f.subs(sub))
    assert sp.cancel(at(N) + e*j**3/(16*E**4)) == 0
    assert sp.cancel(at(A) - e*j**3*discr(M, n)/(256*E**6)) == 0
    assert sp.cancel(at(H) - 3*j**4*(M**2-3*n)/(4*E**4)) == 0
    assert sp.cancel(at(G) + 3*j**6*(2*M**3-9*M*n+27*n**2)/(16*E**6)) == 0
    print("Quartic discriminant, covariants and marked reversed point")
    X, Y, Z = sp.symbols("X Y Z")
    delta = (X-Y)*(X-Z)*(Y-Z)
    a0, b0 = (X-Y)*U, (Y-Z)*V
    Q, N0 = a0-b0, Z*a0-X*b0
    F = sp.prod(sp.factor(N0-L*Q) for L in (X, Y, Z))
    assert sp.expand(F + e*j**3*delta**2) == 0
    # The difference m-b has numerator (X-Z) a0 b0 (p1-p3).
    assert sp.cancel((X-Z)*a0*b0*(P[0]-P[2]) - e*j**3*delta/(4*E**2)) == 0
    assert sp.factor(Z*(X-Y)+X*(Y-Z)-Y*(X-Z)) == 0
    print("Marked cross ratios and the sixth-root specialization")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    factors()
    inverse()
    diagonal()
    quartic()
