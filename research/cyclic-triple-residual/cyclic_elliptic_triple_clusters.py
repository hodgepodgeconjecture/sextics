"""Polynomial checks for cyclic-elliptic-triple-clusters.md."""
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_branched import minimum_order


def quotient():
    # Remove pure terms with no q factor. The note estimates their
    # actual Weierstrass quotients, including the distant simple root.
    F = original()
    H = sp.cancel((F-F.subs(q, 0))/q)
    phi = u**3+3*(u+e*A)**3
    lead = 2*(v**2*phi+q**3*(v*u-q*B))
    # 0 < m < 1, m < R <= 2m. Use only eA in this part.
    X = sp.Symbol("X")
    diff = sp.cancel((H-lead).subs(A, X/e))
    assert sp.denom(diff) == 1
    for m, r in [(0, 0), (1, 1), (1, 2), (sp.Rational(1, 2), 1), (sp.Rational(1, 2), sp.Rational(3, 4))]:
        w = {u: r+m, q: r, B: m, X: r+m, e: 1, v: 0, j: 0, k: 0, C: 3}
        assert minimum_order(diff, w) >= m+4*r
        val = minimum_order(diff.subs({j: 2, k: 3}), w)
        assert val >= 3*(r+m)
        if 0 < m < 1:
            assert val > 3*(r+m)
    print("Mixed and divisible pure terms checked on the weight triangle.")


def polynomial_rows():
    F, Y, T, R, L, Z, a, b, c, V = ring("Y,T,R,L,Z,a,b,c,V", sp.GF(5))
    P = (T*Y+R)**3+3*(T*Y+R+L)**3
    assert P.coeff_wrt(Y, 2) == 3*T**2*(4*R+3*L)
    assert P.coeff_wrt(Y, 1) == 3*T*(R**2+3*(R+L)**2)
    assert P.compose({R: F.zero, Y: F.zero}) == 3*L**3
    assert (R**2+3*(R+L)**2).compose(L, 2*R) == 3*R**2
    # Leading rows at a simple root with nonzero T, in the centered
    # coordinate. Positive-order changes of slopes drop out.
    U = a*Z+R+b*Z**2
    G = U**3+3*(U+L)**3
    assert G.coeff_wrt(Z, 1) == 3*a*(R**2+3*(R+L)**2)
    assert G.coeff_wrt(Z, 2) == 3*a**2*(4*R+3*L)+3*b*(R**2+3*(R+L)**2)
    assert (R**2+3*(R+L)**2).compose(L, 2*R).compose(R, -V*T**3) == 3*V**2*T**6
    # For a centered monic double cluster and a linear L, the nonzero
    # constant case with T a multiple of Q needs a genuine slope.
    Q = Z**2+b
    rem = (a*Z+c)**3 % Q
    assert rem == (3*a*c**2-b*a**3)*Z+c**3-3*b*a**2*c
    print("Three cubic rows and both simple-root tests verified.")


if __name__ == "__main__":
    quotient()
    polynomial_rows()
