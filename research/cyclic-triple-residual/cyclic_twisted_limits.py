"""Exact checks for cyclic-twisted-limits.md, over the rationals.

The chart replay reads the fixed instance and checks all coefficients of the
moving-ratio equation. No numerical roots or random specializations are used.
"""
import sympy as sp

from cyclic_twisted_sections import check_chart, k

a, b, d, x, y, w = sp.symbols("a b d x y w")
z, t, s = sp.symbols("z t s")


def terms(a, b, d):
    return (a**6 + b**6 + d**6 + k*a**3*d**3,
            b*(a**3 + d**3), a*d**3, a**2, a*b)


def check_line():
    # t=1, the second coordinate is b(1,1/2) in the two columns.
    H, C, E, I, J = terms(z, z+sp.Rational(1, 2), z+1)
    H = sp.expand(H - (3+k)*(z+sp.Rational(1, 2))**6)
    assert H.coeff(z, 6) == H.coeff(z, 5) == 0
    U, V, R, S = X = sp.symbols("U V R S")
    f = sp.expand(H + k*(C*U + E*V + I*R + J*S))
    M, rhs = sp.linear_eq_to_matrix([f.coeff(z, i) for i in range(1, 5)], X)
    assert M.det() != 0
    u, v, r, h = M.inv()*rhs
    assert (u, v, r, h) == (-sp.Rational(39, 8), 0, -sp.Rational(9, 2), 9)
    assert r*h != u*v**3
    print("The four linear equations at t=1 violate the product identity.")


def check_flexes():
    # H(1,b,t)=0, b^6=V. Remove the factor b from C.
    V = -1-t**6-k*t**3
    g = sp.diff(V, t)/(6*V)
    H = z**6 + V*(z+g)**6 + (t*z+1)**6 + k*z**3*(t*z+1)**3
    C = (z+g)*(z**3+(t*z+1)**3)
    H = sp.Poly(H, z, domain=sp.QQ.frac_field(t))
    assert H.degree() == 4
    F = 28*t**6+191*t**3+28
    assert sp.cancel(H.nth(4) + 15*t*F/(196*V)) == 0

    def coprime(A, B):
        num = sp.cancel(B).as_numer_denom()[0]
        assert sp.gcd(sp.Poly(A, t), sp.Poly(num, t)).degree() == 0

    coprime(F, t*V*(1+t**3))
    coprime(F, H.nth(3))
    residual = sum(H.nth(i)*z**i for i in range(4))
    num = lambda r: sp.cancel(r).as_numer_denom()[0]
    coprime(F, sp.resultant(num(residual), num(C), z))
    # At w=0 a nonflex would require H on the tangent to be proportional to C.
    minors = [num(H.nth(4)*sp.expand(C).coeff(z, i)-(1+t**3)*H.nth(i)) for i in range(4)]
    assert sp.gcd_list(minors) == 1
    # Either zero end coordinate gives the same two polynomials up to units.
    assert sp.gcd(sp.Poly(1+k*z**3, z), sp.Poly(z*(1+z**3), z)).degree() == 0
    print("Flex classification and the residual cubic coprimality verified.")


def check_hyperflex():
    B, g, e, l, m, D = sp.symbols("B g e l m D")
    d0, b0, w0 = t*z+e, B*z+g, m*z+l
    H, C, E, I, J = terms(z, b0, d0)
    f = sp.expand(H-b0**6+k*((C*x + E*w0) + (I*x*w0**2 + J*w0)) + D*w0**3)
    coeff = [f.coeff(z, i) for i in range(7)]
    assert sp.expand(coeff[5] - (3*t**2*(2*t**3+k)*e+k*t**3*m)) == 0
    assert sp.expand(coeff[4].diff(l)-k*t**3) == 0
    assert sp.expand(coeff[3].diff(g)-k*x*(1+t**3)) == 0
    assert coeff[4].diff(g) == coeff[4].diff(D) == 0
    assert coeff[3].diff(D) == m**3
    assert all(sp.Poly(h, B, l, g, D).total_degree() <= 1 for h in coeff[3:])
    assert sp.expand(coeff[0]-e**6-k*g*e**3*x-D*l**3) == 0
    low = [sp.expand(h.subs({m: 0, e: 0})/k) for h in coeff]
    assert sp.expand(low[4]-(1+t**3)*x*B-t**3*l) == 0
    assert sp.expand(low[2]-l*(B+x*l)) == 0

    def force_nonzero(r):
        h = sp.resultant(r, x**6+1, x)
        assert sp.gcd(sp.Poly(s**2+k*s+1, s), sp.Poly(h, s)).degree() == 0

    force_nonzero(x**2*(1+s)-s)
    N = 6*s+3*k
    force_nonzero((N-3*k*s*x)**3+27*k**3*s*x**3*(1+s)**2)
    print("Both hyperflex tests hold for all roots of the two defining polynomials.")


def check_pencil():
    # Normalize X^3+Y^3+W^3=0. Set j^2=-1, m^3=j and w=c0 W.
    X, Y, W, c0, m, h = sp.symbols("X Y W c0 m h", nonzero=True)
    H, C, E, I, J = terms(a, b, d)
    A = k*(C*X*Y/m + E*Y*c0*W/m)
    B = k*(I*X*Y*c0**2*W**2/m + J*Y**3*c0*W/m**3)
    F = H*h**3 + A*h**2 + B*h + X**6-Y**6+c0**6*W**6
    alt = F-F.xreplace({X: Y, Y: X})
    Q = X**2+X*Y+Y**2
    wanted = (Y-X)*W*(k*c0*a*d**3*h**2/m + k*c0*a*b*Q*h/m**3 + 2*Q*W**2)
    assert sp.expand(alt-wanted-2*(X**3-Y**3)*(X**3+Y**3+W**3)) == 0

    K = -2*m**3/(k*c0)
    R = a**2*h/W**2
    const = 1+c0**6
    red = R**3+K**6/R**3+const+k*(K+c0**2)*R*X*Y/(m*W**2)
    err = sp.cancel(F.subs({b: K*W**2/(a*h), d: 0})-W**6*red)
    assert sp.expand(err-(X**3-Y**3-W**3)*(X**3+Y**3+W**3)) == 0
    print("The exchange and remaining pencil identity agree on the elliptic curve.")


if __name__ == "__main__":
    check_chart()
    check_line()
    check_flexes()
    check_hyperflex()
    check_pencil()
