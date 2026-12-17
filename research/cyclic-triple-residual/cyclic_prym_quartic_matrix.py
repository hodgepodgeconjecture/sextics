"""Quartic trace matrix and its branch divisor. Prepared with OpenAI Codex assistance."""
import sympy as sp


def identities():
    x, a, b, c, y, z = sp.symbols("x a b c y z")
    P = sp.Poly((a+b*x+c*x*x)**2-1-x**3, x)
    p = [P.nth(i) for i in range(5)]
    assert sp.expand(P.diff().as_expr()+2*((b+2*c*x)*(-a-b*x-c*x**2)
                                            +sp.Rational(3, 2)*x**2)) == 0
    # The three non-leading coefficients of the divided difference in x.
    B = sp.Matrix(3, 1, lambda i, _: sum(p[i+1+j]*y**j for j in range(4-i)))
    diff = (sp.Matrix([1, x, x**2]).dot(B)+p[4]*x**3)*(x-y)
    assert sp.expand(diff-P.as_expr()+P.eval(y)) == 0

    # Newton sums for four generic roots.
    sums = [4]
    for k in range(1, 7):
        u = sum(p[4-j]*(sums[k-j] if k != j else j)
                for j in range(1, min(k, 4)+1))
        sums.append(sp.cancel(-u/p[4]))
    # Subtract the means. Constant coefficients of B cancel.
    V = sp.Matrix(3, 3, lambda i, j: sums[i+j+2]-sums[i+1]*sums[j+1]/4)
    D = sp.Matrix(3, 3, lambda i, j: p[i+j+2] if i+j+2 <= 4 else 0)
    G = (D*V*D.T/4).applyfunc(sp.cancel)
    delta = P.discriminant()
    assert sp.expand(256*G.det()-delta) == 0
    vars3 = (a, b, c)
    assert sp.Poly(delta, *vars3).total_degree() == 8
    assert max(sp.Poly(f, *vars3).total_degree() for f in G) == 4
    gradient = sp.Matrix([delta.diff(v) for v in vars3])
    for t in G*gradient:
        quotient, remainder = sp.div(t, delta, *vars3)
        assert remainder == 0 and sp.Poly(quotient, *vars3).total_degree() == 3
    # Homogenize the hyperplane coordinates, removing the projection factor.
    raw = sp.discriminant((a+b*x+c*x**2)**2-z**2*(1+x**3), x)
    assert sp.expand(raw-z**12*delta.subs({v:v/z for v in vars3})) == 0
    assert sp.Poly(raw, z).terms()[-1][0] == (4,)
    print("inverse trace determinant = octic / 256, gradient and projection factor checked")

    # Independent inverse computation modulo P on three smooth fibers.
    for values in [(0, 1, 2), (1, 2, 3), (3, -1, 1)]:
        rule = dict(zip(vars3, values))
        f = sp.Poly(P.as_expr().subs(rule), x, domain=sp.QQ)
        assert f.discriminant() != 0
        W = []
        u = -2*sp.invert(f.diff(), f)
        for _ in range(3):
            W.append(sp.Matrix(4, 4, lambda i, j: (u*x**j % f).nth(i)))
            u = u*x % f
        assert all(w.trace() == 0 for w in W)
        metric = sp.Matrix(3, 3, lambda i, j: (W[i]*W[j]).trace())
        assert metric*G.subs(rule) == sp.eye(3)
    print("three independent rational trace-pairing checks")


def jets():
    # Local model t=z^e, t=u^2. Test both the integral threshold and the
    # first surviving coefficient in the normal trace with ramification.
    for e in range(1, 65):
        for d in range(e+1):
            least = (e+1)//2
            assert (least+d < e) == (e >= 2*(d+1))
            assert (0 <= e-1-d-least) == (e >= 2*(d+1))
            for k in range(e+1):
                assert (2*k-e >= 0) == (k >= least)
    print("half orders and normal trace bounds through index 64 checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    identities()
    jets()
