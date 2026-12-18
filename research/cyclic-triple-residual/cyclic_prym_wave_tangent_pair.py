"""Exact checks for tangent pairs and the six local residues.

Run with Python 3.10+, SymPy and python-flint 0.9. These checks do not
test the compact criterion. Prepared with OpenAI Codex assistance.
"""

from flint import nmod, nmod_mat, nmod_poly
from sympy import cancel, diff, expand, symbols


def identities():
    k, A, B, z, lam, x, o = symbols("k A B z l x o")
    m, b = k*x+A, k+B*x
    p, q = k+B*lam, A+k*lam
    s, c = (2*k*lam+B*lam**2)/(3*z), (2*A*lam+k*lam**2)/(3*z)
    t, u = p*x+q, s*x+c
    assert expand(m*m+3*z*b*u-t*t) == 0
    J = 2*m**3+9*z*m*b*u+27*z**2*o
    assert expand(J+m**3-3*m*t**2-27*z**2*o) == 0
    assert cancel(diff(u, lam)-2*t/(3*z)) == 0
    assert cancel(diff(s, lam)-2*p/(3*z)) == 0

    r, H = symbols("r H")
    # Differentiate r^6 = (4-H^2)/27 with dH = 1.
    dr = -2*H/(27*6*r**5)
    eta = diff(1/r**2, r)*dr/(H/r**3)
    assert cancel(eta-2*r/(3*27*r**6)) == 0

    t1, t2 = symbols("t1 t2")
    P, E = t1*t2, t1+t2
    coef = symbols("a:7")
    numerator = sum(coef[i]*(t1**i*t2**3-t2**i*t1**3) for i in range(7))
    F = ((coef[6]*P**3-coef[0])*(E**2-P)
         + (coef[5]*P**3-coef[1]*P)*E + coef[4]*P**3-coef[2]*P**2)
    assert expand(numerator-(t1-t2)*F) == 0

    # g = a_3 and h = a_2. Compare the equations at finite E and e = gE.
    g, h, v, e = symbols("g h v e")
    inv_p = -g/h
    scaled = ((g-coef[0]*inv_p**3)*(v**2+h/g)
              + (h-coef[1]*inv_p**2)*v + coef[4]-coef[2]*inv_p)
    assert expand(scaled).subs(g, 0) == h+h*v+coef[4]
    assert expand(g*scaled.subs(v, e/g)).subs(g, 0) == e**2+h*e

    # Partial fractions for each of the two slope tests. In Q[X]/(X^6+1)
    # sum X^j over the six roots, including negative exponents.
    S = symbols("S")
    for d in (2, 4):
        # (S^6+1)/(S-X) = sum X^j S^(5-j).
        assert expand((S-x)*sum(x**j*S**(5-j) for j in range(6))) == S**6-x**6
        result = sum(6*(-1)**((j-d)//6)*S**(5-j)
                     for j in range(6) if (j-d) % 6 == 0)
        assert result == 6*S**(5-d)


MOD = 1009
N = 6
T = nmod_poly([0, 1], MOD)
ONE = T**0
K = nmod(5, MOD)/7
INTERPOLATE = nmod_mat([[i**j for j in range(7)] for i in range(7)], MOD).inv()


def inv(x):
    assert x[0] != 0
    return x.inverse_series_trunc(N)


def jet(x):
    return x.truncate(N)


def ordinary():
    z, a, lam = (nmod(i, MOD) for i in (8, 1, 2))
    w = z*z-4
    D = w-4*a*K*K
    A = a*K*K*w/D
    B = 2*a*K*K*(w+2*K)/D
    C = K*K*(1+a*(w+4*K))/D
    x = (T-A-K*lam)/(K+B*lam)
    u = ((2*K*lam+B*lam**2)*x+2*A*lam+K*lam**2)/(3*z)
    m, b = K*x+A, K+B*x
    J = 2*m**3+9*z*m*b*u+27*z*z*(x**6+u**6+1+C*x*x*u*u)
    assert m*m+3*z*b*u == T**2 and J[0] and J[6]
    A1 = J[6]*T**3-J[0]
    B1 = J[5]*T**3-J[1]*T
    C1 = J[4]*T**3-J[2]*T**2
    disc = B1**2-4*A1*(C1-A1*T)
    assert disc == nmod_poly([0, 881, 184, 329, 57, 383, 931, 540], MOD)
    assert disc.gcd(disc.derivative()) == ONE
    P, E, t1, t2 = (nmod(i, MOD) for i in (7, 778, 602, 176))
    assert A1(P)*(E*E-P)+B1(P)*E+C1(P) == 0
    assert t1*t2 == P and t1+t2 == E and t1 != t2
    H = J(t1)/t1**3
    assert H == J(t2)/t2**3 == 163
    b0 = nmod(252, MOD)
    assert b0**6 == a**4*(1+4*a)**5*D**3*(4-H**2)/(27*z**2)
    print("Degree-seven discriminant squarefree, ordinary pair", t1, t2, H)


def coefficients(z, a, lam):
    """Along a truncated arc, interpolate J in its position variable."""
    w = z*z-4
    D = w-4*a*K*K
    A = jet(a*K*K*w*inv(D))
    B = jet(2*a*K*K*(w+2*K)*inv(D))
    C = jet(K*K*(1+a*(w+4*K))*inv(D))
    p, q = jet(K+B*lam), A+K*lam
    s = jet((2*K*lam+B*lam**2)/(3*z))
    c = jet((2*A*lam+K*lam**2)/(3*z))
    values = []
    for i in range(7):
        x = jet((i-q)*inv(p))
        u = jet(s*x+c)
        m, b = K*x+A, K+B*x
        assert jet(m*m+3*z*b*u) == i*i*ONE
        values.append(jet(2*m**3+9*z*m*b*u+27*z**2*(x**6+u**6+1+C*x*x*u*u)))
    J = [jet(sum(INTERPOLATE[j, i]*f for i, f in enumerate(values)))
         for j in range(7)]
    assert J[6] == jet(27*z*z*(1+s**6)*inv(p)**6)
    assert J[5] == jet(27*z*z*6*s**5*c*inv(p)**5-6*q*J[6])
    return s, p, J, values[1]


def branches(J):
    """Hensel lift both E branches with g of positive order."""
    b, c, d, _, f, h, g = J
    assert g[0] == 0 and h[0] != 0
    A = jet(1+b*g**2*inv(h)**3)
    B = jet(h-c*g**2*inv(h)**2)
    C = jet(f+d*g*inv(h))
    E = jet(-(A*h+C)*inv(B))
    e = jet(-B*inv(A))
    for _ in range(N):
        E = jet(-(A*(g*E**2+h)+C)*inv(B))
        e = jet(-(B+g*(A*h+C)*inv(e))*inv(A))
    assert not jet(A*(g*E**2+h)+B*E+C)
    assert not jet(A*(e**2+g*h)+B*e+g*C)
    # On the finite branch compute the constant term of g times the
    # average of H(t_i). Terms from nonpositive powers vanish mod g.
    gH = jet((g**2*E**3+3*g*h*E + h*(g*E**2+2*h) + g*f*E)/2)
    assert gH[0] == h[0]**2
    # On the pole branch use g*t_1 and t_2, retaining the cancellation
    # of three negative powers of g in H(t_1).
    t = ONE
    for _ in range(N):
        t = jet((g*t*t-h)*inv(e))
    r = jet(e-g*t)
    assert jet(r*t+h) == 0*ONE and r[0] == -h[0] and t[0] == 1
    H = jet(sum(J[i]*t**i for i in range(7))*inv(t)**3)
    assert not jet(sum(J[i]*r**i*g**(6-i) for i in range(7))-g**3*r**3*H)
    return H, jet(r-g*t)


def residues():
    z = nmod(211, MOD)
    w = z*z-4
    B = 2*K*K*(w+2*K)/(w-4*K*K)
    assert B
    polynomial = ((2*K*T+B*T**2)/(3*z))**6+1
    roots = polynomial.roots()
    assert polynomial.degree() == 12 and len(roots) == 12
    sums = {}
    for l, mult in roots:
        assert mult == 1
        lam = l*ONE
        s, p, J, J1 = coefficients(z, ONE, lam+T)
        xi, h, g = s[0], J[5][0], J[6]
        assert xi**6 == -1 and s[1] == 2*p[0]/(3*z) and g[1]
        assert h and p[0] and J1[0]**2 != 4
        H, gd = branches(J)
        assert H[0] == J1[0] and gd[0] == -h
        sa, _, Ja, _ = coefficients(z, ONE+T, lam)
        Ha, _ = branches(Ja)
        # Get H_circ,a at fixed s separately by moving the tangent.
        dl = -K*K*(w+2*K)*w*l*l/((w-4*K*K)**2*p[0])
        sc, _, _, Jc = coefficients(z, ONE+T, lam+dl*T)
        assert sc[1] == sa[1]+dl*s[1] == 0
        assert Jc[1] and Jc[0] == H[0]
        L = -p[0]*(4-Jc[0]**2)/(12*xi**2*h**2*Jc[1])
        # In (lambda, z, a) use g*delta and the two independent arcs
        # to compute the determinant of dH, dg, dz at g = 0.
        det = Ha[1]*g[1]-H[1]*Ja[6][1]
        assert det == Jc[1]*g[1]
        value = -gd[0]**2*L*det/(9*g[1]*p[0]*(4-H[0]**2))
        assert 108*xi**2*value == 1
        sums[int(xi)] = sums.get(int(xi), 0)+value
    assert len(sums) == 6
    assert all(54*xi**2*val == 1 for xi, val in sums.items())
    print("Twelve simple tangents, normalized residues", *sorted(sums.items()))


if __name__ == "__main__":
    identities()
    ordinary()
    residues()
