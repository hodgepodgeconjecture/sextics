"""Exact identities for the genus-four / sixth-root transfer in cyclic-prym.md."""

from pathlib import Path

import sympy as sy
import yaml


s, z, T, x, w, t, p = sy.symbols("s z T x w t p")
r, c, d, ell, m, n, b = sy.symbols("r c d ell m n b")
D = p**2-4*p**3-4*n+18*n*p-27*n**2


def zero(expr):
    assert sy.cancel(expr) == 0, sy.factor(expr)


def target():
    file = Path(__file__).resolve().parents[2]/"data/cyclic-triple-residual/instance.rec"
    data = yaml.safe_load(file.read_text())
    variables = sy.symbols("X0 X1 X2 Y0 Y1 Y2")
    image = (r*w**2, 1, T, c*w**3, d*w**3, w)
    F, A = (sy.sympify(data[key]).subs(dict(zip(variables, image))) for key in ("F", "A"))
    k = sy.Rational(5, 7)
    l0 = k*(r**3+r*d+c*d)
    m0 = r**6+k*(r**3*c*d+r**2*c*d+r*d**3)
    n0 = c**6+d**6
    f = T**6+l0*s*T**3+1+s+m0*s**2+n0*s**3
    zero(F-f.subs(s, w**6))
    jac = sy.Matrix(image[0:1]+image[2:]).jacobian((r, T, c, d, w)).det()
    zero(A*jac/(6*w**5) - r**3*c**3*(w**6)**3/6)
    assert data["q"] == 1
    pt = {r: 1, c: 1, d: 1}
    J = sy.Matrix([l0, m0, n0]).jacobian((r, c, d)).subs(pt).det()
    assert J == sy.Rational(360, 49)
    assert l0.subs(pt)*n0.subs(pt)*(27*n0.subs(pt)-1)
    for v in (m0, m0-l0**2/4):
        assert D.subs({p: v, n: n0}).subs(pt)
    print("protected equation, density and dominant parameter map:", J)


def elliptic():
    A, B, C, E, q = sy.symbols("A B C E q")
    P = A*s**3+B*s**2+C*s+E
    H = (B**2-3*A*C)*s**2+(B*C-9*A*E)*s+C**2-3*B*E
    J = 2*P.diff(s)*H-3*P*H.diff(s)
    zero(J**2-4*H**3+27*sy.discriminant(P, s)*P**2)
    zero((H.diff(s)-2*H*P.diff(s)/(3*P))*2*q/(J) + 2*q/(3*P))

    a, L = sy.symbols("a L")
    # The first map has x^2 - 2 z U x / L + a = 0, z = -L(1+a)/2.
    U = L*(x+a/x)/(2*z)
    zero((x**3*z**2*(U**2-1)-x*(x**2-1)*L**2*(x**2-a**2)/4)
         .subs(z, -L*(1+a)/2))
    zero((1/U.diff(x))/(x**2*T**4)-2*z/(L*T**4*(x**2-a)))
    zero(1/(x**2-a)+1/((a/x)**2-a)+1/a)
    zero((-2*T**3/(L*T**4*(-1-2*T**3/L)))-6*T/(6*T**5+3*L*T**2))

    # The discriminant scaling in the second map and its differential.
    tx = x**2/(1-x**2)
    zero(tx**5*(1+tx)**3/(x*(1+tx)**2)**6 - (x*(x**2-1))**4)
    zero(tx.diff(x)/(x*(1+tx)**2)-2)
    lam = ell**2/4
    tp = (p-b)/(m-p)
    rule = {b: m-lam}
    Y6 = tp**5*(1+tp)**3*D
    yy = ell*(p-b)*D/(2*(m-p))  # y times Y
    zero((yy**6/Y6 - (p-b)*(m-p)**2*D**5).subs(rule))
    zero((tp.diff(p)-ell*yy/(2*(p-b)*(m-p)*D)).subs(rule))
    print("both elliptic maps, trace and sixth-root twists OK")


def pairing():
    M = 1+s+p*s**2+n*s**3
    zero(sy.discriminant(M, s)-D)
    zero(sy.discriminant(D, p)+16*n*(27*n-1)**3)
    assert sy.factor(sy.det(sy.Matrix([[9*n-u, 2*(1-3*u)] for u in (b, m)]))
                     - 2*(m-b)*(1-27*n)) == 0

    # D/P'(alpha)^2 = n^2 (beta-gamma)^2 for the three roots.
    roots = sy.symbols("i j k")
    e1 = sum(roots)
    e2 = sum(roots[i]*roots[(i+1) % 3] for i in range(3))
    e3 = sy.prod(roots)
    for j, expected in enumerate((e1*e2-9*e3, 2*(e2**2-3*e1*e3)), 1):
        zero(sum(roots[i]**j*(roots[(i+1) % 3]-roots[(i+2) % 3])**2
                 for i in range(3))-expected)
    a1, a2, a3 = -p/n, 1/n, -1/n
    zero(n**2*(a1*a2-9*a3)-(9*n-p))
    zero(2*n**2*(a2**2-3*a1*a3)-2*(1-3*p))

    for val, sign in [(b, 1), (m, -1)]:
        for h in (9*n-p, 2*(1-3*p)):
            C = sign*h.subs(p, val)/(3*ell*D.subs(p, val))
            Y = -sign*3*ell*h.subs(p, val)/((m-b)*D.subs(p, val))
            zero((Y+36*C).subs(b, m-ell**2/4))
    print("cubic moments and both columns of the two period pairings OK")


def exact():
    zero((9*n-p)*D.diff(n)-2*(1-3*p)*D.diff(p)-18*D)
    f = (p-b)*(m-p)**2*D**5
    raw = 9-(9*n-p)*f.diff(n)/(6*f)
    g = 2*(1-3*p)
    reduced = (1-3*p)*(1/(p-b)+2/(p-m))/3
    zero(raw - (g.diff(p) - g*f.diff(p)/(6*f)) - reduced)
    print("source derivative and one rational integration by parts OK")


if __name__ == "__main__":
    target()
    elliptic()
    pairing()
    exact()
