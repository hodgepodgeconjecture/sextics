"""Finite fibers over (s,lambda,a) in cyclic-elliptic-triple.md, Section 4."""
import sympy as sp
from sympy.polys.rings import ring


def eliminate(general, export=False):
    R, Z, v, D, b, f, L, a, B = ring("Z,v,D,b,f,L,a,B", sp.GF(5))
    if not general:
        # Top weighted equations at f=1.
        f, L, a, B = R.one, R.zero, R.zero, R.zero
    S = 2*v-v**2
    Q = Z**2+D
    W = 3*(-2*L*v**2+2*B*v+S*f)
    M = B*Z+W

    def numerator(U, mu, y):
        # mu^3 P with U representing mu times the actual cubic,
        # and y representing mu times the final constant of L.
        T = U+mu*(L*Z**2+a*Z)+y
        # At top weight W need not vanish. It occurs only in Q^5 M.
        middle = Q+M if general else Q
        tail = M**5*(Q+M) if general else R.zero
        return (2*v**2*Q*(U**3+3*T**3)+2*v*U*Q**3*middle*mu**2
                -2*(Q**5*M+tail)*mu**3)

    U = Z**3+f*Z**2
    top = numerator(U, R.one, b)
    assert not top.coeff_wrt(Z, 10)
    U = S*U-top.coeff_wrt(Z, 9)*Z
    T = numerator(U, S, S*b)
    assert not T.coeff_wrt(Z, 9)
    c = -T.coeff_wrt(Z, 8).exquo(S**2)
    U = S*U+c
    T = numerator(U, S**2, S**2*b)
    assert not T.coeff_wrt(Z, 8)
    if export:
        assert general
        entries = [T.coeff_wrt(Z, k) for k in range(7, 1, -1)]
        entries[-1] -= f*entries[-2]
        return entries, v, B
    X, Y, P, J = [T.coeff_wrt(Z, k) for k in (7, 6, 5, 4)]
    assert X.degree(b) == 1
    y = X.coeff_wrt(b, 1)
    assert (2-v)*y == v**2*((2+v)*L+2*f+4*B)*S**6
    assert (2-v)**2*X.coeff_wrt(D, 2) == -2*v**3*(v+2)*S**6
    assert (2-v)**2*Y.coeff_wrt(b, 1).coeff_wrt(D, 1) == 2*v**2*(v-1)*S**6
    assert P.degree(b) <= 2 and J.degree(b) <= 2
    r = 2*v**2*S**6
    assert (2-v)**2*P.coeff_wrt(b, 2) == r*(v**2+v+1)
    assert (2-v)**2*J.coeff_wrt(b, 2) == r*((f+L)*(v**2+v+1)-2*L*v**2)
    if general:
        for k, F in enumerate((X, Y, P, J), 4):
            assert all(2*m[2]+3*m[3]+m[4] <= k for m in F)
        print("General cubic and quadratic coefficients verified.")
        return

    # Replace b by n/y in the top forms. Only v and v-2 are inverted.
    n = b*y-X
    assert n.degree(b) <= 0
    U = y*U+(n-b*y)*U.diff(b)
    assert U.degree(b) <= 0
    T = numerator(U, S**2*y, S**2*n)
    assert not T.coeff_wrt(Z, 7)
    x, d = sp.symbols("v D")
    forms = []
    for k in (6, 5, 4):
        P = sp.Poly(T.coeff_wrt(Z, k).as_expr(), d, x, modulus=5)
        assert not P.is_zero
        for factor in (x, x-2):
            divisor = sp.Poly(factor, d, x, modulus=5)
            while True:
                quotient, rem = P.div(divisor)
                if not rem.is_zero:
                    break
                P = quotient
        forms.append(P.as_expr())
    assert [sp.degree(F, d) for F in forms] == [3, 4, 4]
    r1, r2 = [sp.Poly(sp.resultant(forms[0], P, d), x, modulus=5) for P in forms[1:]]
    gcd = r1.gcd(r2)
    assert gcd == sp.Poly((x+2)*(x-2)**12, x, modulus=5)
    print("Resultant gcd after removing powers of V and V-2 from the inputs:", gcd.factor_list())


if __name__ == "__main__":
    eliminate(True)
    eliminate(False)
