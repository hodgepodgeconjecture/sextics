"""Exact checks for cyclic-elliptic-triple-both.md."""
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_branched import minimum_order, infinity


def weights():
    # Through degree 19 with t^3=e, the only mixed error that survives
    # after division by q is a multiple of Q^2 U. Handle arithmetic
    # constants at their actual precision, including j and k.
    F = original()
    low = (v*u*q**4-q**5*B+v**2*q*(u**3+3*(u+e*A)**3)
           +v*u*q**3*(e*B-u))
    diff = F-2*low+42*v**5*C
    for delta in (0, sp.Rational(1, 5), sp.Rational(1, 3)):
        w = {u: 5*delta, q: 3*delta, e: 1, A: max(0, 5*delta-1),
             B: 2*delta, C: 17*delta, v: 0, j: 0, k: 0}
        assert minimum_order(diff, w) >= 17*delta
        m = minimum_order(diff.subs({j: 2, k: 3}), w)
        assert m >= 20*delta
        assert 1+17*delta >= 20*delta
    print("Original polynomial verified through weight 19 in thirds.")


def local():
    R, Z, b, V, G = ring("Z,b,V,G", sp.GF(5))
    Q = Z**3+b
    T = Z**2
    U = Q*T
    L = -b*Z**2
    assert U+L == Z**5
    assert U**3+3*(U+L)**3+3*b**5 == Q**3*(T**3+3*Q**2)
    # The order-t contribution from U^3 in the congruence modulo Q^3.
    R0 = -V*T**3 % Q
    assert R0 == -V*b**2
    assert not ((3*Q**2*T**2*R0).diff(Z)+6*V*Q*Q.diff(Z)*Z**10) % Q**2
    # Cleared by 9 b^5, so no inversion is needed.
    H = -G*Z**5+6*V*b**5*Q*Q.diff(Z)
    assert not (Z**10*H-b**5*(G+6*V*Q*Q.diff(Z)*Z**10)) % Q**2
    assert H.coeff_wrt(Z, 5) == -G+3*V*b**5
    print("Triple disk and degree-five derivative obstruction verified.")


def global_rows():
    R, x, Y, r, d, g, h, K, I, J, N = ring(
        "x,Y,r,d,g,h,K,I,J,N", sp.GF(5))
    P = 3*x+2*x**2
    T = 2*x+g*x**2+h*x**3+K*x**4
    S = x*(x**2+r*x+d)
    vhat = P+T+S*Y
    F = 3*vhat**2+(3*x**2+2*x)*vhat+x**7
    assert F.coeff_wrt(Y, 1) == T*S
    assert F.coeff_wrt(Y, 0) == 3*(T**2-P**2)+x**7
    assert F.coeff_wrt(Y, 2) == 3*S**2
    odd = (T*S).compose({h: -K*r, g: K*(r**2-d)})
    assert odd.coeff_wrt(x, 7) == K
    assert not odd.coeff_wrt(x, 6) and not odd.coeff_wrt(x, 5)
    assert odd.coeff_wrt(x, 4) == 2+K*r*(r**2-2*d)
    assert (T*S).coeff_wrt(x, 3) == 2*r+g*d
    body = T**2-P**2+S**2*(I*x+J*x**2+N*x**3)+2*x**7
    rows = [body.coeff_wrt(x, i) for i in (5, 6, 7)]
    assert rows == [
        d**2*N+2*r*d*J+(r**2+2*d)*I+4*K+2*g*h,
        2*r*d*N+(r**2+2*d)*J+2*r*I+2*g*K+h**2,
        (r**2+2*d)*N+2*r*J+I+2*h*K+2]
    assert rows[0].diff(N)*rows[1].diff(J)-rows[0].diff(J)*rows[1].diff(N) == (
        2*d**2*(d+r**2))
    print("Odd and even global rows and rank divisor verified.")


def examples():
    # A witness against each possible identity of rational functions.
    for r, d, expected in [(1, 1, [(4, 1, 1)]), (2, 1, [(i, (4+i) % 5, 1) for i in range(5)])]:
        K = -2*pow(r*(r*r-2*d), -1, 5) % 5
        h, g = -K*r, K*(r*r-d)
        ell, b = (2*r+g*d)*3, -K*3
        I = ((2+g-d**4*ell**6*pow(b**5, -1, 5))*pow(3*d*d, -1, 5)) % 5
        assert I == 1
        ans = []
        for J in range(5):
            for N in range(5):
                if (d*d*N+2*r*d*J+(r*r+2*d)*I+4*K+2*g*h) % 5:
                    continue
                if (2*r*d*N+(r*r+2*d)*J+2*r*I+2*g*K+h*h) % 5:
                    continue
                ans.append((J, N, ((r*r+2*d)*N+2*r*J+I+2*h*K+2) % 5))
        assert ans == expected
        if (d+r*r) % 5 == 0:
            # The seventh row is constant along the affine line.
            assert (2*r-(r*r+2*d)*2*r*pow(d, -1, 5)) % 5 == 0
    print("Nonidentity witnesses verified off and on the rank divisor.")


if __name__ == "__main__":
    weights()
    infinity()
    local()
    global_rows()
    examples()
