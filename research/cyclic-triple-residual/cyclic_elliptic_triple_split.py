"""Three zeros and one on the triple-root plane. See cyclic-elliptic-triple-split.md."""
import numpy as np
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_drop import solve
from cyclic_elliptic_triple import constants, polynomial


def section(z, y, H, m):
    # Numerators in 1,x,...,x^4,Y,xY,x^2 Y. Impose the two jets at P'.
    d = int(H[1])*pow(2*y, -1, m) % m
    return np.column_stack([y*z[:, 3], y*z[:, 4]+d*z[:, 3], z]) % m


def divided(z, y, H, precision):
    # All 25+23 polynomial coefficients, before using the 12 forced zeros.
    m = 5*precision
    u, q, v, A, B, C = section(z, y, H, m)
    j, K = constants(m)
    rows = np.array([u, v, K*(u+5*A), j*(v+5*C), q, j*(q+5*B)]) % m
    coef = np.zeros((25, 7), dtype=np.int64)
    basis = [(i, 0) for i in range(5)]+[(i, 1) for i in range(3)]
    for powers, k in polynomial.items():
        term = coef*0
        term[0, 0] = k
        for row, n in zip(rows, powers):
            for _ in range(n):
                out = coef*0
                for r, (i, l) in zip(row, basis):
                    if r:
                        out[i:, l:] += term[:25-i, :7-l]*r
                term = out % m
        coef += term
    H = H.copy()
    H[0] = y*y % m
    for j in range(6, 1, -1):
        coef[:, j-2] += np.convolve(coef[:, j] % m, H)[:25]
    F = np.r_[coef[:, 0], coef[:23, 1]] % m
    assert not (F % 5).any()
    return F//5


def seed():
    y, b, c = 1, 1, 3
    Q = np.array([1, b, c])
    H = np.array([1, 4, 4, 1, 4])
    x = sp.Symbol("x")
    curve = sp.Poly(sum(int(t)*x**i for i, t in enumerate(H)), x, modulus=5)
    assert curve.gcd(curve.diff()).degree() == 0 and H[4]
    d = int(H[1])*pow(2*y, -1, 5) % 5
    assert (d+b*y-3) % 5 == 0
    assert (2-y*c-d*b-(H[2]-d*d)*pow(2*y, -1, 5)) % 5
    r = np.convolve(Q, Q)
    assert (r[2]**2-r[1]*r[3]) % 5
    high = np.array([[r[w-k] if w-k <= 4 else 0 for k in (2, 3, 4)] for w in (5, 6, 7)])
    assert solve(high)[0] == 3
    F = np.convolve(r, H)
    assert list(F[5:8] % 5) == [0, 0, 3]
    F[0] += y*y
    F[2:5] -= np.convolve([3, 2], [3, 2])
    F *= 4
    F[7] += 3
    A = np.r_[F[5:], 0, 0, 0, 0] % 5
    B = np.r_[F[:5], 3*y*Q] % 5
    V = np.r_[y, 3, 2, 0, 0, Q]
    z = np.array([[0, 0, 1, 0, 0, 0], [0, 1, 0, 0, 0, 0], V[2:],
                  A[2:], B[2:], [0]*6]) % 5
    assert np.array_equal(section(z, y, H, 5)[2:5], [V, A, B])
    assert not divided(z, y, H, 5).any()
    return z, y, H


def lift():
    z, y, H = seed()
    w = divided(z, y, H, 25)
    units = np.eye(36, dtype=int).reshape(-1, 6, 6)
    J = np.array([(divided(z+5*e, y, H, 25)-w) % 25//5 for e in units]).T
    K = J[:, :30]
    # Entries 9,10 prescribe q(0),q'(0) at P, and 21,22 do so for A.
    # The two triangular changes have diagonal 2y.
    aug = np.vstack([K, np.eye(30, dtype=int)[[9, 10, 21, 22]]])
    assert [solve(M)[0] for M in (K, J, aug)] == [21, 27, 25]
    print("Ranks 21 without C, 27 with C, 25 without C and with four jet constraints.")
    for m in (5, 25, 125):
        error = divided(z, y, H, 5*m)
        assert not (error % m).any()
        rhs = -error//m
        if m == 5:
            # alpha=0, p=3 at this seed.
            X = solve(aug, np.r_[rhs, 0, 0, 0, 4])[1]
        elif m == 25:
            X = solve(aug[:49], np.r_[rhs, 0])[1]
        else:
            X = solve(K, rhs)[1]
        assert X is not None
        z[:5] += m*X.reshape(5, 6)
    err = divided(z, y, H, 3125)
    assert not (err % 625).any()
    assert solve(J, -err//625)[1] is None
    print("All 48 coefficients of 7F vanish modulo 3125. The next row correction fails.")


def jets():
    R, Z, v, g, c, a, d, k, l, p, r, s, j, t = ring(
        "Z,v,g,c,a,d,k,l,p,r,s,j,t", sp.GF(5))
    U = Z**4+g*Z**2+c+t*(k*Z**3+r*Z)
    Q = Z**3+t*(d*Z**2+s)
    A = a+t*(l*Z**3+p*Z)
    W = v+t*j*Z
    M = -v**2+t*v*(1-2*j)*Z
    F = (W**2*Q*(U**3+3*(U+A)**3)+W*U*Q**3*(M+t*Q)
         -W*U**2*Q*(M+t*Q)**2-M*Q**5+Q**3*M**3-3*t*Q**4*M**2)
    P, L = F.coeff_wrt(t, 0), F.coeff_wrt(t, 1)
    for form, var, i, power in [(0, g, 13, 2), (0, c, 11, 2), (0, a, 9, 3),
                                (1, k, 14, 2), (1, r, 12, 2), (1, p, 10, 3)]:
        value = (P, L)[form].coeff_wrt(Z, i)
        assert value.diff(var) == 2*v**power
        sub = var-value.exquo(2*v**power)
        if var == a:
            assert sub == 2*v**3+v**2
        if var == p:
            assert sub == (j+l)*(v**2+2*v)+2*s+2*v**3-2*v**2
        P, L = P.compose(var, sub), L.compose(var, sub)
    assert all(not P.coeff_wrt(Z, i) for i in (13, 11, 9))
    assert all(not L.coeff_wrt(Z, i) for i in (14, 12, 10))
    print("Six triangular local equations checked.")


def obstruction():
    R, Z, u, v, w, r, d, b, L, a = ring("Z,u,v,w,r,d,b,L,a", sp.GF(5))
    U = Z**4+u*Z**2+v*Z+w
    Q = Z**3+r*Z**2+d*Z+b
    P = U**3+3*(U+L+a*Z)**3+Q**4
    for i, var in [(11, r), (10, u), (9, v), (8, w)]:
        h = P.coeff_wrt(Z, i)
        P = P.compose(var, var-h.exquo(h.diff(var)))
    equations = [P.coeff_wrt(Z, i) for i in range(7, 2, -1)]
    assert equations[:2] == [-2*b*d, a**2-b**2-2*d**3]
    for var in (a, d, b, L):
        forms = [F.compose(var, R.one).as_expr() for F in equations]
        variables = [x.as_expr() for x in (a, d, b, L) if x != var]
        assert list(sp.groebner(forms, *variables, modulus=5)) == [1]
    print("The top equations at the triple mark have only the origin.")


def simple_mark():
    # Lower bounds in ninths. The leading valuations of U_0, U_1 exceed
    # 12, 4 respectively. D=eA, D_0 has valuation 12, D_i (i>0) at least 9.
    # At the second test U_1,B_0 have valuation at least 9.
    X, e, K, j = sp.symbols("X e K j")
    u, D, B = [sp.symbols(name+"0:4") for name in ("u", "D", "B")]
    U, T, M = [sum(c*X**i for i, c in enumerate(row)) for row in (u, D, B)]
    gens = (X, e, K, j, *u, *D, *B)
    mixed = 0
    for powers, coeff in polynomial.items():
        if coeff == 7:
            continue
        i, _, k, p, r, s = powers
        # Purely u terms after cancellation have at least five factors
        # of U or U+D, treated separately in the note.
        if r+s:
            mixed += U**i*K**k*(U+T)**k*j**(p+s)*X**r*(X+e*M)**s
    # The pure q contribution has no coefficients below X^4 of order <4.
    for degree in (2, 3):
        form = sp.Poly(sp.expand(mixed).coeff(X, degree), *gens)
        low = []
        for exps, coeff in form.terms():
            def weight(h):
                return sum(i*w for i, w in zip(exps, (0, 9, 0, 0, 12, h, 0, 0,
                                                       12, 9, 9, 9, h, 0, 0, 0)))
            if degree == 2:
                # For 4 < h < 9 the only term at or below 24+h.
                if weight(4) >= 28 and weight(9) >= 33 and (
                        weight(4) > 28 or weight(9) > 33 or exps[4]):
                    continue
            elif weight(9) > 24 or (weight(9) == 24 and exps[4]):
                continue
            low.append(coeff*sp.prod(x**n for x, n in zip(gens, exps)))
        assert low == [3*K**3*j*u[degree-1]*D[0]**2]
    print("The two simple-mark coefficients each have just one lowest mixed term.")


if __name__ == "__main__":
    jets()
    obstruction()
    simple_mark()
    lift()
