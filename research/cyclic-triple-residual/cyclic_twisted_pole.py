"""Exact local and special-fiber checks for cyclic-twisted-pole.md."""
import sympy as sp

from cyclic_twisted_limits import check_chart, terms, k as kappa


def simple_zero():
    z, t, g, w, lam, rho, B, e = sp.symbols("z t g w lam rho B e")
    a, b, d, y = z, g+B*z, t*z+e, lam+rho*z
    H, C, J, I, K = terms(a, b, d)
    F = H+kappa*(C*y+J*y*w+I*y*w**2+K*y**3*w)+1+y**6+w**6
    variables = (B, lam, rho, e)
    zero = dict.fromkeys(variables, 0)
    rows = [sp.expand(F).coeff(z, n) for n in (1, 2, 3, 5)]
    M = sp.Matrix(rows).jacobian(variables).subs(zero)
    assert sp.expand(M.det()-6*g**5*(kappa*w**2)**2*3*t**2*(2*t**3+kappa)) == 0
    assert sp.gcd(sp.Poly(t**6+kappa*t**3+1, t),
                  sp.Poly(t**2*(2*t**3+kappa), t)).degree() == 0
    print("At the simple zero the four local coefficient equations have full rank.")


def double_zero():
    # Work in the linear forms convention with the units in the note.
    # Column powers of z from y, 1/xi and U=z U', after division by z^6.
    powers = [yp+3*xp+up-6 for yp, xp, up in (
        (0, 0, 6), (1, 1, 4), (1, 1, 4), (1, 2, 2), (3, 2, 2), (0, 3, 0))]
    assert powers == [0, 2, 2, 3, 5, 3]
    z, G, G3 = sp.symbols("z G G3")
    M = sp.symbols("a b d")
    N = sp.symbols("A B E")
    U = [m+n*z**2*(G+z**3*G3) for m, n in zip(M, N)]
    pieces = (*terms(*U), sp.Integer(1))
    factors = sp.symbols("f g i k L")
    thirds = sp.symbols("f3 g3 i3 k3 L3")
    units = [1]+[v+z**3*w for v, w in zip(factors, thirds)]
    # Truncated products retain every coefficient through z^5.
    co = lambda p, n: sp.expand(p).coeff(z, n)
    def coeff(n):
        return sum(co(p*q, n-r) for r, p, q in zip(powers, pieces, units) if n >= r)
    a, b, d = M
    A = N[0]
    _, C, J, _, _ = terms(*M)
    assert sp.expand(coeff(3)-a**2*factors[2]-factors[4]) == 0
    known = C*thirds[0]+J*thirds[1]+a*b*factors[3]
    # Eliminate the z^5 contribution G3 grad(H)(M).N with the order-two row.
    difference = G*coeff(5)-G3*coeff(2)
    bounded = G*known-G3*(C*factors[0]+J*factors[1])
    assert sp.expand(difference-bounded-2*a*A*G**2*factors[2]) == 0
    print("At the double zero, degrees two, three and five give the claimed elimination.")


def specialize():
    X, Y, W, c, q = sp.symbols("X Y W c q")
    L = X+Y
    alpha, beta = c+1/c, c-1/c
    D = X**6-Y**6+c**2*W**6
    cubic = X**3+Y**3+W**3
    assert sp.rem(sp.expand(D+c*W**3*(alpha*X**3+beta*Y**3)), cubic, W) == 0
    U = -c*(alpha*X**3+beta*Y**3)*L**3
    delta = U-U.xreplace({X: Y, Y: X})
    quartic = L*(2*L**3-W**3)
    assert sp.rem(sp.expand(3*delta+2*(X-Y)*L*quartic), cubic, W) == 0
    # Set W=1. The quartic has no root at W=0.
    Q = sp.Poly(quartic.subs({Y: 0, X: q, W: 1}), q, modulus=5)
    assert Q.degree() == 4 and Q.gcd(Q.diff()).degree() == 0
    assert all(3*n-3 > n for n in (2, 3))
    print("The anti-invariant quartic is squarefree in characteristic five.")


if __name__ == "__main__":
    check_chart()
    simple_zero()
    double_zero()
    specialize()
