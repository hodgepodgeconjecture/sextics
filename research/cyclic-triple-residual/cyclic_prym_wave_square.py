"""A quadratic square in the wave construction.

Use Python 3.10+ and python-flint 0.9. Check all 24 positions at once
in the finite algebra, then test the rational trace on tangent vectors.
Prepared with OpenAI Codex assistance.
"""

from flint import fmpq, fmpq_poly, nmod, nmod_mat, nmod_poly


def inverse(v, modulus):
    g, a, _ = v.xgcd(modulus)
    assert g == 1
    return a


def packet(prime=None, data=(1, 2, 3, 5, 7)):
    def scalar(v):
        return nmod(v, prime) if prime else fmpq(v)

    def poly(x):
        return nmod_poly(x, prime) if prime else fmpq_poly(x)

    u = poly([0, 1])
    rho, d, j, l, E = map(scalar, data)
    z = 1/rho**3
    b = 2*j*l
    n = E-2*z*d**3
    m = j+3*z*d
    c = j*l**2-3*rho*z*d**2
    g = rho*u**2+d
    A = g+l*u
    o = u**6+c*u**2+n
    S = j*A**2+E
    assert S == -z*g**3+m*g**2+b*u*g+o
    L = -3*z*g**2+2*m*g+b*u
    M = m-3*z*g
    N = -z
    H = j*(j*A**2-3*E)
    K = 2*j*j*A*(j*A**2+9*E)
    delta = -4*j**3*E
    assert 4*H**3-K**2 == 27*delta*S**2
    assert 3*S*H.derivative()-2*H*S.derivative() == K*A.derivative()
    I = L**2-3*M*S
    J = 2*L**3-9*L*M*S+27*N*S**2
    i = m**2+3*z*b*u
    y = 2*m**3+9*z*m*b*u+27*z**2*o
    p = (4*i**3-y**2)/(27*z*z)
    F = delta*I**3-p*H**3
    assert 4*I**3-J**2 == 27*p*S**2
    assert [v.degree() for v in (S, I, J, H, K, p, F)] == [4, 8, 12, 4, 6, 12, 24]
    assert S.gcd(S.derivative()*L*p) == p.gcd(p.derivative()) == 1
    assert F.gcd(F.derivative()*I*J*H*K*S*p) == 1
    ip = inverse(F.derivative(), F)
    root = J*H*inverse(I*K, F) % F
    assert not (root**6*delta-p) % F
    ip2 = inverse(81*p, F)
    # The regular correction to the relative primitive is at most constant.
    U = I*H*K*(2*I*J.derivative()-3*I.derivative()*J)
    U += (54*L*F-27*I**2*J*delta)*S*A.derivative()
    U, rem = divmod(U, 162*S**2)
    assert not rem and U.degree() <= 24
    assert not (6*U-root*F.derivative()) % F

    def trace(v):
        return ((v % F)*F.derivative() % F)[23]/F[24]

    def velocity(R, D, T, B, Y):
        dz = -3*z*R/rho
        db = 2*j*B+2*T*l
        dn = Y-2*dz*d**3-6*z*d*d*D
        dm = T+3*dz*d+3*z*D
        dc = T*l*l+2*j*l*B-3*(R*z+rho*dz)*d*d-6*rho*z*d*D
        dg = R*u**2+D
        da = dg+B*u
        do = dc*u**2+dn
        dS = T*A**2+2*j*A*da+Y
        dL = -3*dz*g**2-6*z*g*dg+2*dm*g+2*m*dg+db*u
        dM = dm-3*dz*g-3*z*dg
        dH = T*(j*A**2-3*E)+j*(dS-4*Y)
        dd = delta*(3*T/j+Y/E)
        dI = 2*L*dL-3*dM*S-3*M*dS
        di = 2*m*dm+3*(dz*b+z*db)*u
        dy = 6*m**2*dm+9*(dz*m*b+z*dm*b+z*m*db)*u+54*dz*z*o+27*z*z*do
        dp = (12*i**2*di-2*y*dy)/(27*z**2)-2*dz/z*p
        dF = dd*I**3+3*delta*dI*I**2-dp*H**3-3*p*dH*H**2
        du = -dF*ip % F
        die = di+i.derivative()*du
        dye = dy+y.derivative()*du
        # The absolute elliptic differential multiplied by Z^2/Y_*.
        eta = (2*i*dye-3*y*die)*root*ip2*(1/z) % F
        pred = rho**2*z*(2*dz/z+Y/E-3*T/j)
        chi = da+A*(T/j-Y/E)/2
        assert 3*S*dH-2*H*dS-S*H*(dd/delta) == K*chi
        change = A.derivative()*(-dM+M*(Y/E)-2*g*(dz+N*(Y/E)))+chi*M.derivative()
        assert change.degree() <= 3 and change[3] == pred
        assert trace(eta) == trace(u*eta) == 0
        val = trace(u**2*eta)
        assert 3*val == -2*pred
        return val

    values = [velocity(*[scalar(int(i == v)) for i in range(5)]) for v in range(5)]
    print("24 positions, scaled absolute moments", *values)


def outer(prime, x0, rho0, d0, point):
    def scalar(v):
        return nmod(v, prime)

    d = nmod_poly([0, 1], prime)
    x, rho, k = scalar(x0), scalar(rho0), scalar(5)/7
    z = rho**(-3)
    w = z*z-4
    h = 1+2*k/w
    B = h*x
    M = k*x-3*z*d
    C = k*k*x*x/w+3*rho*z*d*d
    E = 1+x**6+2*z*d**3
    K = k-2*B*M
    D = C+B**2*M-k*B
    f = k*k-4*M*C
    L = k*k*w*D+(k*k+w)*f
    g = f*L*E
    assert g.degree() == 9 and g.gcd(g.derivative()) == 1
    assert D.degree() == 2 and D.gcd(f*D.derivative()) == 1
    assert 4*M*D+f == K**2
    t0 = f(d0)/(4*D(d0))
    j0 = t0+M(d0)
    l0 = (k+2*B*t0)/(2*j0)
    assert t0*(w+4*t0)*L(d0)*E(d0)*K(d0)
    assert (j0, l0, E(d0)) == point
    packet(prime, (rho0, d0, *point))

    def deriv(v):
        X, R, Y = v
        Z = (-3*z/rho)*R
        W = 2*z*Z
        BB = h*X-2*k*x/w**2*W
        MM = k*X-3*Z*d-3*z*Y
        CC = 2*k*k*x/w*X-k*k*x*x/w**2*W+3*(R*z+rho*Z)*d*d+6*rho*z*d*Y
        EE = 6*x**5*X+2*Z*d**3+6*z*d**2*Y
        KK = -2*BB*M-2*B*MM
        DD = CC+2*B*BB*M+B*B*MM-k*BB
        ff = -4*(MM*C+M*CC)
        LL = k*k*w*DD+(k*k+w)*ff+W*(k*k*D+f)
        tang = (ff*L*E+f*LL*E+f*L*EE) % g
        return tang, (EE, KK, DD, Z, ff, LL)

    units = [[d**i if a == j else d*0 for a in range(3)]
             for j, count in enumerate((4, 4, 6)) for i in range(count)]
    cols = [deriv(v)[0] for v in units]
    mat = nmod_mat([[int(c[i]) for c in cols] for i in range(9)], prime)
    N, nv = mat.nullspace()
    assert nv == 5

    def trace(num, den, t):
        q = f-4*t*D
        return (num*inverse(den, q) % q)[2]/q[3]

    rows, vectors = [], []
    for j in range(nv):
        v = [sum(N[i, j]*units[i][a] for i in range(len(units))) for a in range(3)]
        vectors.append(v)
        tg, (EE, KK, DD, Z, ff, LL) = deriv(v)
        assert tg == EE % E == ff % f == LL % L == 0
        num = K*(EE//E+2*Z/z)*D+3*K*DD-6*KK*D
        assert num.degree() <= 7
        vals = [trace(num, D*D, t) for t in range(6)]
        assert all(a-2*b+c == 0 for a, b, c in zip(vals, vals[1:], vals[2:]))
        rows.append([int(a) for a in vals[:2]])
    T = nmod_mat(rows, prime).transpose()
    basis, count = T.nullspace()
    assert count == 3
    # The two direction matrices for the three freely variable coefficients.
    P, Q = [nmod_mat([[int(v[l][i]) for v in vectors] for i in range(4)], prime)*basis
            for l in range(2)]
    jets = []
    for order in range(1, 4):
        a = [[int(P[l, j]) if i == b+1 else int(Q[l, j]) if i == b else 0
              for i in range(order+1) for j in range(count)]
             for b in range(order) for l in range(4)]
        jets.append(nmod_mat(a, prime).rank())
    assert jets == [4, 8, 12]
    print("Prime, tangencies, trace, successive symbol ranks", prime, mat.rank(), T.rank(), *jets)


if __name__ == "__main__":
    packet()
    outer(1009, 2, 3, 1, (238, 947, 663))
    outer(1013, 3, 7, 2, (914, 436, 733))
