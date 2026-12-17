"""Čech and elliptic identities for the finite-cover test.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations
import sympy as sy


def check_cech():
    h, d, p, q = [sy.Matrix(sy.symbols(name+"0:4")) for name in "hdpq"]
    b = h*d.T-d*h.T
    det = lambda *columns: sy.Matrix.hstack(*columns).det(method="domain-ge")
    unit = sy.eye(4)
    c = sy.Matrix([det(h, unit[:, i], p, q) for i in range(4)])
    D = det(h, d, p, q)
    assert sy.expand(h.dot(c)) == 0
    assert (b*c-h*D).applyfunc(sy.expand) == sy.zeros(4, 1)

    def u(i, j):
        return b[i, j]/(h[i]*h[j])

    def v(i, j, k):
        ell = 6-i-j-k
        return (-1)**(3-ell)*c[ell]/(h[i]*h[j]*h[k])

    def logdiff(i, j, r):
        return r[j]/h[j]-r[i]/h[i]

    def lift(i, j):
        # Lift the difference of the exterior pairs with rows i and j zero.
        def exterior(k):
            a = p-h*p[k]/h[k]
            z = q-h*q[k]/h[k]
            return a*z.T-z*a.T
        delta = exterior(j)-exterior(i)
        a = delta[i, :].T/h[i]
        assert a[i] == 0 and sy.cancel(a[j]) == 0
        assert (h*a.T-a*h.T-delta).applyfunc(sy.cancel) == sy.zeros(4)
        return a

    lifts = {ij: lift(*ij) for ij in combinations(range(4), 2)}
    for i, j, k in combinations(range(4), 3):
        assert sy.cancel(u(i, j)-logdiff(i, j, d)) == 0
        value = (logdiff(i, j, p)*logdiff(j, k, q)
                 - logdiff(i, j, q)*logdiff(j, k, p))
        assert sy.cancel(v(i, j, k)-value) == 0
        delta = lifts[j, k]-lifts[i, k]+lifts[i, j]
        assert (delta+v(i, j, k)*h).applyfunc(sy.cancel) == sy.zeros(4, 1)

    def correction(i, j, k):
        return (2*u(i, j)+u(j, k))*v(i, j, k)

    delta = (correction(1, 2, 3)-correction(0, 2, 3)
             + correction(0, 1, 3)-correction(0, 1, 2))
    assert sy.cancel(D/sy.prod(h)-3*u(0, 1)*v(1, 2, 3)-delta) == 0
    print("Euler lifts and cup coefficient 3 verified")


def check_elliptic():
    x, y = sy.symbols("x y")
    z = -x/y
    s = sy.Matrix([1, x, y, x**2])
    psi = sy.Matrix([1/z, z, -z**2, z**3])
    P = sy.Matrix([[0, -y, -x**2, -x*y], [0, 0, -x, -y],
                   [0, 0, 0, -x], [0, 0, 0, 0]])

    def degree(f):
        rem = sy.rem(f, y**2-x**3-1, y)
        return max((2*i+3*j for (i, j), a in sy.Poly(rem, x, y).terms() if a),
                   default=-sy.oo)

    for entry in psi*s.T-P-sy.eye(4)/z:
        num, den = sy.fraction(sy.cancel(entry))
        assert degree(den) >= 0 and degree(num) <= degree(den)
    print("All 16 principal-part identities on y^2 = x^3 + 1 verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    check_cech()
    check_elliptic()
