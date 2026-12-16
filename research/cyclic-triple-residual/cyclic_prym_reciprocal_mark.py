"""Identities for the reciprocal point. Prepared with OpenAI Codex assistance."""
import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


def elliptic():
    a, c, u, da, dc, eps = sp.symbols("a c U da dc eps")
    # In logarithmic derivatives U^3=a^3+c^3.
    x = eps*a*c/u**2
    y = (a**3-c**3)/u**3
    zero(((y**2-x**3)*u**6).expand().subs(eps**3, -4)
         - (a**3+c**3)**2)
    dx = x*(da/a + dc/c - 2*(a*a*da+c*c*dc)/(a**3+c**3))
    zero(dx*u**2/eps - (a*dc-c*da)*(a**3-c**3)/(a**3+c**3))
    t, Y = sp.symbols("t Y")
    # X=t^2. Both quotient curves use the same Y^2=1+t^6.
    zero(((Y/t**3)**2-1-t**-6).subs(Y**2, 1+t**6))
    zero(sp.diff(t**-2, t)/(Y/t**3) + sp.diff(t**2, t)/(t*Y))
    zero((Y/t**3)/(t**-2) - Y/t)
    # Ignore nonzero constants in G, sqrt(h) and the cochain.
    r, beta, D = sp.symbols("r beta D")
    lam = r*u**2 * r*t
    G = r**3*(a**3-c**3)
    zero(D*beta/r**5 * y*u/t - D*beta*G/(r**6*lam))
    # The two characters with exponents reduced in the three torsors.
    T = (6, 3, 2)
    eta = (2, -1, -1)
    lam_exps = (1, 2, 1)
    for sign in (-1, 1):
        chi = tuple((sign*(v-w)) % n
                    for v, w, n in zip(eta, (1, 0, 0), T))
        assert chi == tuple(sign*v % n for v, n in zip(lam_exps, T))
    classes = sp.Matrix([[1, 0, 1], [0, 1, 1]])
    assert classes*sp.Matrix([1, 2, 1]) == sp.Matrix([2, 3])
    assert classes*sp.Matrix([5, 1, 1]) == sp.Matrix([6, 2])


def binary():
    a, b, c, d, v, y = sp.symbols("a b c d v y")
    p0, p1, p2 = sp.symbols("p0 p1 p2")
    S, R, r = a*v+b*y, c*v+d*y, a*d-b*c
    Z = 9*(S**3+R**3)
    P = p0*S**2+p1*S*R+p2*R**2
    H = sp.det(sp.hessian(Z, (v, y)))/36
    zero(H - 81*r**2*S*R)
    G = (Z.diff(v)*H.diff(y)-Z.diff(y)*H.diff(v))/3
    at = {v: 1, y: 0}
    zero(G.subs(at) - 729*r**3*(a**3-c**3))
    first = p1*(a**3-c**3)+2*p2*a**2*c-2*p0*a*c**2
    zero((3*Z*P.diff(y)-2*P*Z.diff(y)).subs(at) - 27*r*first)
    u0, k, t = sp.symbols("u0 k t")
    Z = (u0*t)**3+(c+d*t)**3
    root = k*c/(1-k*d)
    zero((Z.diff(t).subs(t, root)*(1-k*d)**2).cancel()
         - 3*c**2*(u0**3*k**2+d))
    zero((c+d*t).subs(t, root) - c/(1-k*d))


def orders():
    # s=min(row orders), u determinant order, e=order of d_0.
    u, s, e = sp.symbols("u s e")
    k = (e-3*s)/2
    zero((k+e) - 3*(e-s)/2)
    t = k+u-s
    zero(t - (u-2*s) - (e-s)/2)
    zero(s+t - (u-s) - (e-s)/2)
    zero(3*(u-s)+3*s - 3*u)
    B, alpha, gamma, sigma, rho = sp.symbols("B alpha gamma sigma rho")
    common = B-u-2*alpha-(alpha+gamma)/2
    zero(common+2*sigma-2*u+2*alpha+gamma
         - (B-3*u+2*sigma+(gamma-alpha)/2))
    zero(common+2*rho-2*u+alpha+2*gamma
         - (B-3*u+2*rho+3*(gamma-alpha)/2))
    z = sp.Symbol("z")
    zero(B-2*u-2*z-alpha+3*z - (B-2*u+z-alpha))
    # Two contributions to the derivative in the polar fiber.
    a, b, c, d = sp.symbols("a b c d")
    zero(a*(a**2*b+c**2*d) - (a**3+c**3)*b - c**2*(a*d-b*c))
    P = sp.Symbol("P")
    prefactor = B-2*u-2*z-alpha+P
    zero(prefactor + u+alpha - (B-u+P-2*z))
    zero(prefactor + 3*z+s-alpha - (B-2*u+P+z+s-2*alpha))
    for ss in range(-6, 7):
        assert 2*ss + 3*max(-ss, 0) >= 0
    # Weights at the three finite roots, zero and infinity.
    t = sp.Symbol("t")
    w6 = (1+t**3)**2*t**3
    assert sp.degree(w6, t) == 9
    assert (12-sp.degree(w6, t)) == 3
    assert sum([2]*3+[3]*2) == 12


if __name__ == "__main__":
    elliptic()
    binary()
    orders()
    print("reciprocal point, character weights, binary Jacobian, critical point and orders OK")
