"""Exact checks for cyclic-elliptic-triple-branched.md."""
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_split import obstruction


def minimum_order(G, weights):
    # 5=e in the coefficients. The variables j,k can be replaced by
    # their residues once the terms are known to have sufficient order.
    terms = sp.Poly(G, *weights).terms()
    low = sp.oo
    for powers, coeff in terms:
        if not coeff:
            continue
        n = 0
        while coeff % 5 == 0:
            coeff //= 5
            n += 1
        low = min(low, n+sum(i*w for i, w in zip(powers, weights.values())))
    return low


def weight_checks():
    F = original()  # twice Psi
    phi = u**3+3*(u+e*A)**3
    # Retain two low terms with their exact integer coefficients, so
    # their constant and linear terms can be extracted separately.
    at_O = (2*(v**2*q*phi-A*u**5-e**4*A**5*u-e**5*A**6-e**4*q*B**5)
            -7*e**5*B**6-42*v**5*C)
    for s in [sp.S.One, sp.Rational(4, 3)]:
        weights = {e: 1, u: s, q: 3*s-1, A: s-1, B: 0, C: 5, v: 0, j: 0, k: 0}
        assert minimum_order(F-at_O, weights) >= 6*s-1
        assert minimum_order((F-at_O).subs({j: 2, k: 3}), weights) > 6*s-1

    # At P postpone division by q. The two low pure terms are exact.
    # The -3*e^4*q*B^4 in the quotient comes from binom(6,4)=15.
    at_P = (2*q*(v**2*phi-B*q**4-15*e**3*q*B**4+e*v*u*q**2*B
                 -v*u**2*e**2*B**2)-42*e**4*q*B**5-7*e**5*B**6-42*v**5*C)
    for delta in [sp.Rational(1, 3), sp.Rational(4, 9)]:
        weights = {e: 1, u: 4*delta, q: 3*delta, A: 4*delta-1,
                   B: 0, C: 5, v: 0, j: 0, k: 0}
        assert minimum_order(F-at_P, weights) >= 15*delta
        needed = 15*delta+(sp.Rational(2, 9) if delta == sp.Rational(4, 9) else 0)
        assert minimum_order((F-at_P).subs({j: 2, k: 3}), weights) > needed
    print("Original polynomial checked at both ends of the two weight intervals.")


def infinity():
    R, Z, m, l, b, a, V, H = ring("Z,m,l,b,a,V,H", sp.GF(5))
    Q = m*Z**2+l*Z+b
    P = V**2*Q*(Z**3+3*(Z+a)**3)-a*Z**5-H*Q
    assert P.coeff_wrt(Z, 5) == -V**2*m-a
    assert P.coeff_wrt(Z, 4) == -V**2*(l+a*m)
    P = P.compose(l, -a*m)
    assert P.coeff_wrt(Z, 3) == -V**2*b
    assert P.compose(b, R.zero).coeff_wrt(Z, 2) == -m*(V**2*a**3+H)
    print("Infinity comparison in degrees five through two verified.")


def top():
    R, Z, g, h, w, r, d, b, l, a, J = ring("Z,g,h,w,r,d,b,l,a,J", sp.GF(5))
    U = Z**4+g*Z**2+h*Z+w
    Q = Z**3+r*Z**2+d*Z+b
    L = a*Z+l
    P = U**3+3*(U+L)**3+Q**4-J*Q
    assert not P.coeff_wrt(Z, 12)
    for i, x, value in [(11, r, R.zero), (10, g, -2*d),
                        (9, h, -2*(a+b)), (8, w, -2*(l+d**2))]:
        row = P.coeff_wrt(Z, i)
        assert row.degree(x) == 1 and row.diff(x) in (R.one, -R.one, R(2), R(-2))
        assert not row.compose(x, value)
        P = P.compose(x, value)
    assert P.coeff_wrt(Z, 7) == -2*b*d
    assert P.coeff_wrt(Z, 6) == a**2-b**2-2*d**3
    assert P.coeff_wrt(Z, 5) == 2*a*l+2*b*d**2
    # If d != 0, the preceding three equations imply b=l=0, a^2=2d^3.
    assert P.coeff_wrt(Z, 4).compose({b: R.zero, l: R.zero}) == -2*a**2*d-2*d**4
    assert R(-2*2-2) != R.zero
    assert P.coeff_wrt(Z, 4).compose(d, R.zero) == l**2
    for sign in [1, -1]:
        H = P.compose({d: R.zero, l: R.zero, b: sign*a, J: -a**3})
        assert H.degree(Z) <= 0
        assert P.coeff_wrt(Z, 3).diff(J) == -R.one
    print("Two possible signs at weight 4/9 verified.")


def next_coefficients():
    R, Z, V, a, K, t, G, D, W, L = ring("Z,V,a,K,t,G,D,W,L", sp.GF(5))
    for sign in [1, -1]:
        U = Z**4-2*(1+sign)*a*Z+t*G*Z**2+t**2*W
        Q = Z**3+sign*a+t*D*Z
        A0 = a*Z+t*K*Z**2+t**2*L
        P = (U**3+3*(U+A0)**3+Q**4+a**3*Q
             -t*V*U*Q**2-t**2*V**3*U**2)
        first, second = [P.coeff_wrt(t, n) for n in (1, 2)]
        # The two blocks in degrees (10,7) and (8,5) are triangular.
        if sign == 1:
            expected = [K-V, -K**2-2*V**3+V**2, 2*K, -V, -2*K**2]
        else:
            expected = [-K+2*V, -K**2+K*V-2*V**3+2*V**2,
                        2*K-V, -2*K-V, 2*K*V+V**2]
        dv, lv, c4, c1, c2 = expected
        vals = {G: -2*(K+V+D), D: dv,
                W: 2*K**2-K*V-2*V**3+2*V*dv-2*dv**2-2*L, L: lv}
        for variables, degrees in [((G, D), (10, 7)), ((W, L), (8, 5))]:
            H = first if variables[0] == G else second
            for x, idx in zip(variables, degrees):
                row = H.coeff_wrt(Z, idx)
                assert row.degree(x) == 1
                assert row.diff(x) in (R(2), -R(2), 2*a, -2*a)
                assert not row.compose(x, vals[x])
                first = first.compose(x, vals[x])
                second = second.compose(x, vals[x])
                H = H.compose(x, vals[x])
        assert first == c4*a**2*Z**4+c1*a**3*Z
        assert second == c2*a**2*Z**2
    print("Both correction blocks and three residual coefficients verified.")


if __name__ == "__main__":
    obstruction()
    weight_checks()
    infinity()
    top()
    next_coefficients()
