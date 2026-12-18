"""Moving sections with a free level on degree-one del Pezzo surfaces.

Python 3.10+ and python-flint 0.9. Work in the algebra of all 30 positions.
Prepared with OpenAI Codex assistance.
"""

from flint import fmpq, fmpq_poly, nmod, nmod_mat, nmod_poly


def inverse(v, modulus):
    g, a, _ = v.xgcd(modulus)
    assert g == 1
    return a


def morse(u, z, m, b, c, n, prime):
    r = -(6*u**5+2*c*u)/b
    critical = -3*z*r**2+2*m*r+b*u
    levels = (-z*r**3+m*r**2+b*u*r+u**6+c*u**2+n) % critical
    assert critical.degree() == 10 and critical.gcd(critical.derivative()) == 1
    powers = [levels*u**j % critical for j in range(10)]
    multiplication = nmod_mat([[int(col[i]) for col in powers] for i in range(10)], prime)
    f = multiplication.charpoly()
    assert f[0] and f.degree() == 10 and f.gcd(f.derivative()) == 1
    return f


def ten_choices(l, z, m, b, c, n, data, levels):
    h, l0, r0, s, E0 = data
    a2 = -3*z*h**2*l/(2*s)

    def terms(r):
        d = (m*h**2-3*z*h*l*l-3*z*h*h*r-a2*a2)/(2*s)
        e = (2*m*h*l+b*h-z*(l**3+6*l*h*r)-2*d*a2)/(2*s)
        return d, e

    def tests(r):
        d, e = terms(r)
        v2 = m*(l*l+2*h*r)+b*l+c-3*z*(l*l*r+h*r**2)-d*d-2*e*a2
        v1 = r*(2*m*l+b-3*z*l*r)-2*d*e
        return v2, v1

    def coeff(f, a, b1):
        return (a+b1)/2-f, (a-b1)/2, f

    (A, B, C), (U, V, W) = [coeff(*eq) for eq in zip(tests(0), tests(1), tests(-1))]
    f = (A*W-C*U)**2-(A*V-B*U)*(B*W-C*V)
    assert f.degree() == 10 and f.gcd(f.derivative()*(A*V-B*U)) == 1
    r = -(A*W-C*U)*inverse(A*V-B*U, f) % f
    assert all(not v % f for v in tests(r))
    _, e = terms(r)
    E = (-z*r**3+m*r**2+n-e**2) % f
    crit = l*0
    for v in reversed(list(levels)):
        crit = (crit*E+v) % f
    assert (crit*E).gcd(f) == 1
    assert not f(l0) and r(l0) == r0 and E(l0) == E0
    return f[10]


def section(u, z, m, b, c, n, data):
    h, l, r, s, E = data
    g = h*u**2+l*u+r
    o = u**6+c*u**2+n
    q = -z*g**3+m*g**2+b*u*g+o
    a = q[5]/(2*s)
    d = (q[4]-a*a)/(2*s)
    e = (q[3]-2*a*d)/(2*s)
    A = s*u**3+a*u**2+d*u+e
    S = A**2+E
    assert S == q and E*h*l*r*s*z
    L = -3*z*g**2+2*m*g+b*u
    M = m-3*z*g
    I = L**2-3*M*S
    J = 2*L**3-9*L*M*S-27*z*S**2
    H = A*A-3*E
    K = 2*A*(A*A+9*E)
    delta = -4*E
    i = m**2+3*z*b*u
    y = 2*m**3+9*z*m*b*u+27*z**2*o
    p = (4*i**3-y**2)/(27*z*z)
    F = delta*I**3-p*H**3
    assert 4*I**3-J**2 == 27*p*S**2 and 4*H**3-K**2 == 27*delta*S**2
    assert [v.degree() for v in (S, I, J, H, K, p, F)] == [6, 8, 12, 6, 9, 12, 30]
    assert I[8] == 9*z*h and J[12] == -27*z*(1+z*h**3)
    assert F[30] == 27*z*z*s**6
    assert S.gcd(S.derivative()*L*p) == p.gcd(p.derivative()) == 1
    assert F.gcd(F.derivative()*I*J*H*K*S*p) == 1
    assert (J*H).gcd(I*K) == 1
    ip = inverse(F.derivative(), F)
    root = J*H*inverse(I*K, F) % F
    assert not (root**6*delta-p) % F
    ip2 = inverse(81*z*p, F)
    U = I*H*K*(2*I*J.derivative()-3*I.derivative()*J)
    U += S*A.derivative()*(54*L*F-27*I**2*J*delta)
    U, rem = divmod(U, 162*S**2)
    assert not rem and U.degree() <= 30
    assert not (6*U-root*F.derivative()) % F
    iL = inverse(L, A)

    def trace(v):
        return ((v % F)*F.derivative() % F)[29]/F[30]

    def velocity(dz, dm, db, dc, dn, dE):
        do = dc*u**2+dn
        dq = -dz*g**3+dm*g**2+db*u*g+do
        dg = ((dE-dq)*iL) % A
        dA, rem = divmod(L*dg+dq-dE, 2*A)
        assert not rem and dg.degree() <= 2 and dA.degree() <= 3
        dS = 2*A*dA+dE
        dL = -3*dz*g**2-6*z*g*dg+2*dm*g+2*m*dg+db*u
        dM = dm-3*dz*g-3*z*dg
        dH = 2*A*dA-3*dE
        dI = 2*L*dL-3*dM*S-3*M*dS
        di = 2*m*dm+3*(dz*b+z*db)*u
        dy = 6*m**2*dm+9*(dz*m*b+z*dm*b+z*m*db)*u+54*dz*z*o+27*z*z*do
        dp = (12*i**2*di-2*y*dy)/(27*z**2)-2*dz/z*p
        dF = -4*dE*I**3+3*delta*dI*I**2-dp*H**3-3*p*dH*H**2
        du = -dF*ip % F
        # Evaluate the unshifted elliptic map, with Z^2/Y_* factored in.
        eta = (2*i*(dy+y.derivative()*du)-3*y*(di+i.derivative()*du))*root*ip2 % F
        v1 = (dg[2]+h*dz/(3*z))/s
        v2 = (dg[1]+l*(dz/(3*z)-dA[3]/s-dE/(6*E)))/s
        chi = dA-A*(dE/(2*E))
        assert 3*S*dH-2*H*dS-S*H*(dE/E) == K*chi
        change = A.derivative()*(-dM+M*(dE/E)-2*g*(dz-z*dE/E))+chi*M.derivative()
        assert change.degree() <= 4
        assert (change[4], change[3]) == (9*z*v1, 9*z*v2)
        assert trace(eta) == 0 and trace(u*eta) == -6*z*v1
        assert trace(u**2*eta) == -6*z*v2
        if dE:
            assert du.gcd(F) == 1
            ir = inverse(root, F)
            value = trace(du*ir)
            assert value == -6*dg[2]/s and value
            return value, [trace(du*ir**5*u**j) for j in range(1, 9)]
        return None

    for j in range(6):
        result = velocity(*[z*0+int(t == j) for t in range(6)])
    return result


def rational():
    u = fmpq_poly([0, 1])
    value, _ = section(u, fmpq(-3), fmpq(1), fmpq(-19485, 4736),
                       fmpq(-1445275, 151552), fmpq(-94875, 5476),
                       tuple(map(fmpq, (1, 1, 2, 2, 3))))
    assert value == fmpq(-572764122941716992, 11515894330137860095)
    print("Rational transfer", value)


def protected(prime, base, points):
    def scalar(v):
        return nmod(v, prime)

    u = nmod_poly([0, 1], prime)
    x, z, a = map(scalar, base)
    k = scalar(5)/7
    w = z*z-4
    D = w-4*a*k*k
    assert a*(1+4*a)*w*D
    m = k*x+a*k*k*w/D
    b = k+2*a*k*k*(w+2*k)*x/D
    c = k*k*(1+a*(w+4*k))*x*x/D
    n = 1+x**6
    f = morse(u, z, m, b, c, n, prime)
    rows = []
    for pt in points:
        data = tuple(map(scalar, pt))
        assert f(data[-1])
        leading = ten_choices(u, z, m, b, c, n, data, f)
        value, row = section(u, z, m, b, c, n, data)
        rows.append([int(t) for t in row])
    det = nmod_mat(rows, prime).det()
    assert det
    print("Prime, level polynomial constant, last transfer, determinant, last leading term",
          prime, f[0], value, det, leading)


if __name__ == "__main__":
    rational()
    protected(1009, (2, 3, 1),
              [(3, 918, 173, 342, 652), (4, 945, 938, 155, 886),
               (5, 750, 757, 309, 742), (9, 826, 316, 29, 82),
               (10, 638, 322, 90, 553), (26, 374, 660, 390, 28),
               (26, 467, 468, 390, 795), (26, 483, 295, 390, 921)])
    protected(1013, (1, 4, 2),
              [(6, 925, 801, 390, 899), (7, 410, 676, 308, 22),
               (11, 432, 98, 118, 565), (11, 892, 110, 118, 616),
               (11, 916, 910, 118, 133), (20, 677, 651, 154, 134),
               (20, 718, 317, 154, 131), (23, 936, 10, 492, 101)])
