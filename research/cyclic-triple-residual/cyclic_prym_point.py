"""Compact correction from a point of the genus-four curve.

Prepared with OpenAI Codex assistance. Requires SymPy.
"""
import sympy as sp

s, y, T, t, tau = sp.symbols("s y T t tau")


def geometry():
    r, c, d, w, h = sp.symbols("r c d w h")
    k = sp.Rational(5, 7)
    ell = k*(r**3+r*d+c*d)
    m = r**6+k*((r**3+r**2)*c*d+r*d**3)
    n = c**6+d**6
    u, v, x, Y, Z = r*w**2*h, h**3, c*w**3, d*w**3, w*h**2
    F_X = (u**6+v**6+T**6+x**6+Y**6+Z**6
           + k*((u**3+u*Y*Z+v*x*Y)*T**3+u**3*v*x*Y+u**2*x*Y*Z**2+u*v*Y**3*Z))
    F = T**6+ell*s*T**3*h**3+h**18+s*h**12+m*s**2*h**6+n*s**3
    assert sp.expand(F_X-F.subs(s, w**6)) == 0
    determinant = sp.Matrix([u, x, Y, Z]).subs(h, 1).jacobian([r, c, d, w]).det()
    assert sp.expand((v*x*T**4).subs(h, 1)*determinant-c*w**11*T**4) == 0
    p = sp.Symbol("ell")
    num = sp.div(T**6+p*t*T**3-tau**6-p*t*tau**3, T-tau, T)
    assert num[1] == 0
    proj = sum(num[0].expand().coeff(T, j)*T**j for j in (1, 4))
    assert sp.expand(proj - tau*T*(T**3+tau**3+p*t)) == 0
    print("weighted map, vxT^4 chart and projected numerator checked")


def matrix_test(ell, m, n, tau0):
    ell, m, n, tau0 = map(sp.Integer, (ell, m, n, tau0))
    t0 = sp.Integer(1)
    b = m-ell**2/4
    Delta = 1+s+b*s**2+n*s**3
    M = 1+s+m*s**2+n*s**3
    F = T**6+ell*s*T**3+M
    sub = {s: t0, T: tau0}
    assert F.subs(sub) == 0
    assert sp.discriminant(Delta, s)*sp.discriminant(M, s)*ell*n
    z, zbar = y-ell*s/2, -y-ell*s/2
    D = 6*Delta*M
    J = s-t0

    # All columns are divided by eta and multiplied by D*(s-t)^2.
    def N(dDelta, dls):
        return (dDelta*y-Delta*dls)*zbar+3*M*dDelta

    Ns, Nb, Nm = N(Delta.diff(s), ell), N(s**2, -2*s/ell), N(0, 2*s/ell)
    cols = [D*J**2, -Nb*J**2, -Nm*J**2]
    for G in (sp.Integer(1), s, s**2, s**3, y, s*y):
        dG = D*G.diff(s) + 3*M*Delta.diff(s)*y*G.diff(y)
        cols.append(6*(J*(dG-G*Ns)-D*G))

    Q = tau0*(z+tau0**3+ell*t0)
    for j in range(3):
        db, dm, dn = (sp.Integer(i == j) for i in range(3))
        dl = 2*(dm-db)/ell
        dDelta = db*s**2+dn*s**3
        coeff = dl*t0*tau0**3+dm*t0**2+dn*t0**3
        FT, Fs = F.diff(T).subs(sub), F.diff(s).subs(sub)
        if not FT:
            dt = -dDelta.subs(s, t0)/Delta.diff(s).subs(s, t0)
            du = -(dl*t0+ell*dt)/(6*tau0**2)
        elif M.subs(s, t0) == 0:
            dt = -(dm*t0**2+dn*t0**3)/M.diff(s).subs(s, t0)
            du = -(dl*t0+ell*dt)/(3*tau0**2)
        else:
            dt, du = 0, -coeff/FT
        assert coeff+FT*du+Fs*dt == 0
        dz = 3*M*(dDelta*y-Delta*dl*s)
        dQ = du*D*(z+tau0**3+ell*t0)+tau0*(dz+D*(3*tau0**2*du+dl*t0+ell*dt))
        cols.append(J*(dQ-Q*N(dDelta, dl*s))+D*Q*dt)

    polynomials = [sp.Poly(sp.rem(f, y**2+Delta, y), y, s) for f in cols]
    rows = sorted(set().union(*(p.monoms() for p in polynomials)))
    mat = sp.Matrix([[p.coeff_monomial(a) for p in polynomials] for a in rows])
    lhs, rhs = mat[:, :9], mat[:, 9:]
    sol, free = lhs.gauss_jordan_solve(rhs)
    assert free.rows == 0 and lhs.rank() == 9 and lhs*sol == rhs
    print("ell, m, n, tau =", (ell, m, n, tau0),
          "rank 9, A B C for first velocity", tuple(sol[:3, 0]))
    return sol


if __name__ == "__main__":
    geometry()
    matrix_test(1, 1, -5, 1)
    matrix_test(1, 1, -3, -1)
    matrix_test(-2, 2, -3, 1)
