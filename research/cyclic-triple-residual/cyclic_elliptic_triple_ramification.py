"""Short checks for arbitrary coefficient ramification at two double zeros.

See cyclic-elliptic-triple-projection.md. The primitive case uses a uniformizer
pi with pi^3=5. All expansions below pi^3 are in characteristic five.
"""
import sympy as sp
from sympy.polys.rings import ring

from small_denominator_bound import polynomial


def exceptional():
    R, Z, D, b, g, c = ring("Z,D,b,g,c", sp.GF(5))
    for V in (2, 3):
        for f in (0, 1):
            Q = Z**2+D
            U = Z**3+f*Z**2+g*Z+c
            W = 3*V*(2-V)*f
            P = 2*V**2*Q*(U**3+3*(U+b)**3)+2*V*U*Q**4-2*Q**5*W
            # B_1 Z in M only affects degrees 11 and 1 here.
            pivots, left = ((D, b), (g, c)) if V == 2 else ((g, c), (D, b))
            for i, var in zip((9, 8), pivots):
                p = P.coeff_wrt(Z, i)
                slope = p.diff(var)
                assert slope and slope == R(slope.LC)
                P = P.compose(var, var-pow(int(slope.LC), -1, 5)*p)
            assert all(not P.coeff_wrt(Z, i) for i in (10, 9, 8))
            forms = [P.coeff_wrt(Z, i) for i in range(7, 3, -1)]
            if f:
                G = sp.groebner([p.as_expr() for p in forms],
                                *(x.as_expr() for x in left), modulus=5)
                assert list(G) == [1]
            elif V == 2:
                assert forms[:3] == [g**2, 2*c*g, c**2+2*g**3]
            else:
                assert forms[:3] == [R.zero, D*b, D**3-b**2]
    V = sp.Symbol("V")
    r = (2*V)**3+3*(V+2)**3-(2-2*V)
    assert not sp.rem(r, V**2+V+1, V, modulus=5)
    print("Exceptional top forms and the primitive quadratic comparison verified.")


def expansion():
    # Phi / (2*pi^11) at u=pi^3 U, q=pi^2 Q, B=pi M, C=pi^11 N.
    # After dividing the pure differences in Z, reduce modulo (5,pi^3).
    t, U, Q, A, M, N, v = gens = sp.symbols("t U Q A M N v")
    u, q, w = t**3*U, t**2*Q, t**2*(Q+t**2*M)
    x, y = t**3*(U+A), v+t**14*N
    mixed = 0
    for powers, coeff in polynomial.items():
        if coeff == 7:
            assert max(powers) == 6
            continue
        i, j, k, p, r, s = powers
        assert coeff == 5 and not k % 3
        mixed += u**i*v**j*3**(k//3)*x**k*(2*y)**p*q**r*(2*w)**s
    # The pure u difference has order >= 15 after dividing by 5.
    # It can be discarded, as can the pure u^6 part of the mixed sum.
    value = sp.expand(3*(mixed-7*sp.expand(w**6-q**6+y**6-v**6)/t**3)/t**11)
    target = (v**2*Q*(U**3+3*(U+A)**3)+v*U*Q**4
              -M*Q**5-v**5*N-t*v*U**2*Q**3+t**2*v*U*Q**3*M)
    assert not sp.rem(sp.Poly(value-target, *gens, modulus=5).as_expr(), t**3, t)
    print("Mixed terms through order two checked against the fixed record.")


def jets():
    R, Z, t, V, b, c, g, d, r, a, L, p, q, m, f = ring(
        "Z,t,V,b,c,g,d,r,a,L,p,q,m,f", sp.GF(5))
    U = Z**3+c+t*g*Z+t**2*f*Z**2
    Q = Z**2+t*(r*Z+d)
    v = V+t*p*Z+t**2*q*Z**2
    A = b+t*a*Z+t**2*L*Z**2
    # M Q^5 and v^5 N are accounted for separately. Only the leading
    # slope of M can enter the last term (its initial constant is zero).
    P = (v**2*Q*(U**3+3*(U+A)**3)+v*U*Q**4
         -t*v*U**2*Q**3+t**2*v*U*Q**3*m*Z)
    cyclo = V**2+V+1

    def red(h):
        return h.div(cyclo)[1]

    def val(i, j):
        F = P.coeff_wrt(Z, i).coeff_wrt(t, j)
        return red(F.compose(c, (2*V-1)*b))

    assert all(not val(i, 0) for i in range(3, 11))
    assert red(V*val(2, 0)) == -2*(V+1)*b**3
    assert val(7, 1).diff(r) and val(7, 1) == r*val(7, 1).diff(r)
    X, Y = val(9, 1), val(6, 1).exquo(b)
    assert red(X.diff(g)*Y.diff(d)-Y.diff(g)*X.diff(d)) == -V-1
    g0 = 2*V*a-V*b*p-V*b-a+2*b
    d0 = V*b*p+b

    def solve(h):
        return red(h.compose(r, R.zero).compose(g, g0).compose(d, d0))

    assert not solve(X) and not solve(Y)
    assert not val(4, 1)
    assert solve(V*val(3, 1)) == b**2*(-V*a-V*b*p-a)
    T4 = L*V*b+V*a**2+2*V*b**2*p**2+2*a*b*p+b**2*(p**2+2*p-q-1)
    assert solve(val(4, 2)) == b*T4
    print("Primitive first and second coefficient conditions verified.")


def restriction():
    # z=b_-/b_+, V_+=z^3, t=beta, y=Y_+(0).
    R, x, z, t, m, n = ring("x,z,t,m,n", sp.GF(5))
    cyclo = z**6+z**3+1
    assert sp.Poly(cyclo.as_expr(), sp.Symbol("z"), modulus=5).is_irreducible

    def red(p):
        return p.div(cyclo)[1]

    def inv(p):
        w = sp.invert(p.as_expr(), cyclo.as_expr(), sp.Symbol("z"), modulus=5)
        out = R.from_expr(w)
        assert red(p*out) == R.one
        return out

    V = z**3
    y = V-2
    assert red(y**2) == R(3)
    b = red(y*inv(1-z))  # b_+ / beta^4
    bs = red(3*(1+z)*b)
    delta = 1-x*t+x**2*t**2-x**3*t**3

    def scalar(H):
        return red((1+t*x)**2*H+delta**2-(3+2*x)**2)

    H = 3+m*x+3*(m**2+2*n)*x**2
    H -= x**3*scalar(H).coeff_wrt(x, 3)
    H += x**4*(4*bs*t**4-scalar(H).coeff_wrt(x, 4))
    S = scalar(H)
    assert not S.coeff_wrt(x, 3) and 4*S.coeff_wrt(x, 4) == bs*t**4
    As = 4*S.coeff_wrt(x, 5)+3
    Ls = 4*S.coeff_wrt(x, 6)

    def tests(w, Y, b0):
        p = 2+t+(t+m)*Y
        q = -t**2+(t*m+n)*Y
        a = As+3*t**4*Y*m
        L = Ls+3*t**4*Y*n
        B = b0*t**4
        T3 = b0**2*(-w*a-w*B*p-a)
        T4 = L*w*B+w*a*a+2*w*B**2*p**2+2*a*B*p+B**2*(p*p+2*p-q-1)
        return red(T3), red(T4)

    A, C = tests(V, y, b)
    B, D = tests(red(V**2), -y, red(z*b))
    E = red(A-B)
    assert E.degree(n) == 1
    N = red((E.diff(n)*n-E)*inv(E.diff(n).exquo(t**3)))

    def substitute(F):
        assert F.degree(n) <= 2
        out = red(sum(F.coeff_wrt(n, i)*N**i*t**(6-3*i) for i in range(3)))
        assert out
        while not out.div(t)[1]:
            out = out.exquo(t)
        assert out.degree(m) == 2 and out.degree(t) == 5
        assert out.coeff_wrt(m, 2).exquo(t**3).degree(t) == 0
        return out

    C, D = map(substitute, (C, D))
    res = red(R.from_expr(sp.resultant(C.as_expr(), D.as_expr(), sp.Symbol("m"))))
    assert res.degree(t) == 16 and res.exquo(t**6).coeff_wrt(t, 0)
    assert res.coeff_wrt(t, 16) == z**5+z**2-z-1
    print("Primitive resultant has degree 16 and order 6 in beta.")


if __name__ == "__main__":
    exceptional()
    expansion()
    jets()
    restriction()
