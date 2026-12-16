"""Uniform connectedness at the fixed coefficient.

Prepared with OpenAI Codex assistance. Requires SymPy.
"""
import sympy as sp


def ordered_roots():
    t, P, U, V = sp.symbols("t P U V")
    H = t**2 + t + 1
    n = t**2*(t+1)**2/(4*H**3)
    A = t*(t+1)*(t**2 + t + 4)/(4*H**2)
    B = (t+1)*(4*t**2 + t + 1)/(4*H**2)
    C = -t*(4*t**2 + 7*t + 4)/(4*H**2)
    D = P**2 - 4*P**3 - 4*n + 18*n*P - 27*n**2
    assert sp.cancel(D+4*(P-A)*(P-B)*(P-C)) == 0
    assert sp.cancel(A-B - (t-1)**3*(t+1)/(4*H**2)) == 0
    assert sp.cancel(A-C - t*(t+2)**3/(4*H**2)) == 0
    assert sp.cancel(B-C - (2*t+1)**3/(4*H**2)) == 0
    assert sp.cancel(A-sp.Rational(1, 3) + (t-1)**2*(t+2)**2/(12*H**2)) == 0
    assert sp.cancel(n-sp.Rational(1, 27)
                     + (t-1)**2*(t+2)**2*(2*t+1)**2/(108*H**3)) == 0
    S = -(2*t+1)**3/((t-1)**3*(t+1))
    assert sp.cancel(S - (B-C)/(B-A)) == 0
    assert sp.cancel(S.diff(t)-2*(t+2)**2*(2*t+1)**2/((t-1)**4*(t+1)**2)) == 0
    assert sp.factor(sp.resultant(H, sp.together(U-S).as_numer_denom()[0], t)
                     - 27*(U**2-U+1)) == 0
    # Fractional linear identities need only the formal coordinates.
    x, a, c = sp.symbols("x a c")
    p = c + x*(c-a)/(U-x)
    assert sp.cancel(p.subs(U, 0)-a) == 0
    assert sp.cancel(p.subs(U, 1)-c-x*(c-a)/(1-x)) == 0
    assert sp.cancel(p.subs(U, V)-p-x*(c-a)*(U-V)/((U-x)*(V-x))) == 0
    print("ordered roots and exceptional values of S checked")


def arithmetic_fiber():
    L, r, d = sp.symbols("L r d")
    U = L-r**3-r*d
    Q = 2*r**6-5*r**5+5*L*(r**3+r**2)-sp.Rational(7, 3) + 5*r*d**3-5*r**3*(r+1)*d
    N = d**12+U**6-d**6/27
    assert sp.cancel(Q - (7*r**6+5*((r**3+r**2)*U+r*d**3)-sp.Rational(7, 3))) == 0
    for F, weight in ((Q, 12), (N, 36)):
        assert max(2*i+6*j+3*h for i, j, h in sp.Poly(F, r, L, d).monoms()) == weight
    assert 12*12 + 3*36 - 3*12*3 == 2*72
    tests = [(11, [2, 2, 2, 2, 8, 10, 12, 34]), (31, [3, 69]), (41, [1, 3, 4, 5, 59])]
    for p, expected in tests:
        def reduce_coefficient(F, y, a, x):
            den, num = sp.Poly(F.subs(y, a), d, x).clear_denoms(convert=True)
            return num.set_modulus(p).mul_ground(pow(int(den), -1, p))

        Q0, N0 = [reduce_coefficient(F, L, 0, r) for F in (Q, N)]
        R = Q0.resultant(N0)
        assert R.degree() == 72 and R.is_sqf and R.TC()
        degrees = sorted(f.degree() for f, _ in R.factor_list()[1])
        assert degrees == expected
        print("prime", p, "cycles", degrees)
        if p == 11:
            Q1, N1 = [reduce_coefficient(F, r, 1, L) for F in (Q, N)]
            value = Q1.resultant(N1).diff().eval(0)
            assert value == 3
            print("R_L(1,0) mod 11 =", value)


def origin():
    r, c, d, R, z = sp.symbols("r c d R z")
    k = sp.Rational(5, 7)
    ell = k*(r**3+r*d+c*d)
    m = r**6+k*((r**3+r**2)*c*d+r*d**3)
    n = c**6+d**6
    sub = {r: R*d, c: z*d}
    assert sp.expand(ell.subs(sub)-k*d**2*(R**3*d+R+z)) == 0
    assert sp.expand(n.subs(sub)-d**6*(z**6+1)) == 0
    b = (1+k*z)*R**2+((2-k)*z+k)*R+(1-k)*z**2
    assert sp.cancel((m.subs(sub)/d**4).subs(d, -(R+z)/R**3)-b) == 0
    check = (1+k*z)*b.subs(R, 0)*b.subs(R, -z)*sp.discriminant(b, R)
    assert sp.gcd(check, z**6+1) == 1
    print("twelve simple nonzero points at the origin checked")


if __name__ == "__main__":
    ordered_roots()
    arithmetic_fiber()
    origin()
