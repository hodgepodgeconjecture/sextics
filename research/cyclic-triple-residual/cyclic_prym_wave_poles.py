"""Two moving points in the normalized pair equation.

Python 3.10+, SymPy. Prepared with OpenAI Codex assistance.
"""
import sympy as s

from cyclic_prym_wave import A, B, C, H, I, J, S, at, base, p, v


def matrices():
    da, db, dc = [p.diff(k) for k in base]
    dp = p.diff(v)
    f, g, h = [6*(v**i).diff(v)*p-v**i*dp for i in range(3)]
    assert 3*v*da == 2*A*db+B*dc
    W = [p, da, db, dc, dp, v*f, v*g, v*h, v*db, v*dc, v*p, H]
    coeff = [648*A**2, -54*(4*A**3+27), -540*A**2*B, -216*A*B**2,
             0, 54*A**2, 81*B, 0, -81*(8*A*C+3*B**2), -324*B*C, 486*B, 0]
    assert sum(i*j for i, j in zip(W, coeff)) == 4*A*v*H
    Z = W+[v*v*w for w in (h, db, dc)]
    assert max(w.degree(v) for w in Z) == 13
    matrix = s.Matrix([[at(g).get((i,), 0) for g in Z] for i in range(14)])
    minors = [int(matrix[:i, :i].det(method="domain-ge")) % 1009 for i in (12, 14)]
    assert minors == [689, 180]
    print("Common spaces, two minors modulo 1009", minors)

    # The common quotient direction and its two lifts.
    R = v*(3*B*db+4*C*dc)
    assert 3*v*R == -18*dc+3*v*h-4*A*A*v*db-2*A*B*v*dc
    l, m = 4*A**2, 2*A*B
    left = [3*(R-h)+l*db+m*dc, 9*B*db+12*C*dc-3*(g+6*p), -3*f]
    # Coefficients of t^0,...,t^3 in (v-t) times the previous polynomial.
    result = [v*r-q for r, q in zip(left+[S.zero], [S.zero]+left)]
    assert result == [-18*dc, -l*db-m*dc, 36*p-9*B*db-12*C*dc, -3*dp]


def flows():
    a, b, c, t = coords = s.symbols("A B C t")
    X = s.Matrix([t, -2*a/3, -b/3, 0])
    ell, m = 4*a**2/3+3*b*t, 2*a*b/3+4*c*t
    Z = s.Matrix([0, t*ell, 6+t*m, t**3])
    G = s.Matrix([I.as_expr().subs(s.Symbol("v"), t)/t**4,
                  J.as_expr().subs(s.Symbol("v"), t)/t**6])
    j = G.jacobian(coords)
    assert all(s.cancel(k) == 0 for k in j*X)
    assert all(s.cancel(k) == 0 for k in j*Z)
    assert all(s.expand(k) == 0 for k in Z.jacobian(coords)*X-X.jacobian(coords)*Z+t**2*X)
    val = p.as_expr().subs(s.Symbol("v"), t)
    assert s.expand(sum(u*val.diff(i) for u, i in zip(Z, coords))-12*t**2*val) == 0
    dt = s.Matrix(s.symbols("ta tb tc"))
    X0, Z0 = X[:3, :], Z[:3, :]
    lift = j[:, :3]+j[:, 3:]*dt.T
    V = lift[0, :].T.cross(lift[1, :].T)
    guess = (X0.dot(dt)*Z0+(t**3-Z0.dot(dt))*X0)*81/t**11
    assert all(s.cancel(q) == 0 for q in V-guess)
    print("Two first integrals, bracket and cross product OK")


def moments():
    a, k = s.symbols("a k")
    h, d = a**4*(1+4*a)**5, 1+a*k*k
    b = -25*(5-(a+1/k**2)*h.diff(a)/h)
    r = 1-(a+1/k**2)*(h*d**3).diff(a)/(6*h*d**3)
    assert s.cancel(b+150*r+50) == 0
    print("Residue coefficient -50")


if __name__ == "__main__":
    matrices()
    flows()
    moments()
