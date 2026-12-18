"""A binary cubic on a moving quadratic pencil.

Check the reciprocal family by direct differentiation in the algebra of
its 24 positions. Python 3.10+ with python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

from flint import fmpq, fmpq_mat, fmpq_poly, nmod, nmod_mat, nmod_poly


def inverse(v, modulus):
    g, a, _ = v.xgcd(modulus)
    assert g == 1
    return a


def check(prime, coeff, point, simple=False):
    def scalar(v):
        return nmod(v, prime) if prime else fmpq(v)

    def poly(data):
        return nmod_poly(data, prime) if prime else fmpq_poly(data)

    def matrix(rows):
        return nmod_mat(rows, prime) if prime else fmpq_mat(rows)

    def cols(v):
        return matrix([[p[i] for p in v] for i in range(len(v))])

    u = poly([0, 1])
    z, m, b, c, n = coeff
    d, eps, h, l, r = point
    U = u-d
    V = U**2+eps
    g = h*U*U+l*U+r
    o = u**6+c*u**2+n
    S = -z*g**3+m*g**2+b*u*g+o
    L = -3*z*g**2+2*m*g+b*u
    M = m-3*z*g
    I = L**2-3*M*S
    J = 2*L**3-9*L*M*S-27*z*S**2
    shifted = sum(S[j]*(u+d)**j for j in range(7))
    assert all(shifted[j] == eps**(3-j)*shifted[6-j] for j in range(3))
    A, B = shifted[6], shifted[5]
    C, D = shifted[4]-3*eps*A, shifted[3]-2*eps*B
    assert S == A*V**3+B*V**2*U+C*V*U**2+D*U**3
    if simple:
        assert not d and not l and not r and b*h == D
        assert eps*m*h*h == c and n*m**3*h**6 == c**3*A
    Av = 3*A*V**2+2*B*V*U+C*U**2
    Au = B*V**2+2*C*V*U+3*D*U**2
    h0, h1, h2 = B**2-3*A*C, B*C-9*A*D, C**2-3*B*D
    H = h0*V**2+h1*V*U+h2*U**2
    Hv, Hu = 2*h0*V+h1*U, h1*V+2*h2*U
    K, rem = divmod(3*S*Hv-2*Av*H, U)
    assert not rem
    delta = B**2*C**2-4*A*C**3-4*B**3*D-27*A**2*D**2+18*A*B*C*D
    assert delta and 4*H**3-K**2 == 27*delta*S**2
    i = m**2+3*z*b*u
    y = 2*m**3+9*z*m*b*u+27*z**2*o
    p = (4*i**3-y**2)/(27*z**2)
    assert 4*I**3-J**2 == 27*p*S**2
    F = delta*I**3-p*H**3
    assert F.degree() == 24 and F.gcd(F.derivative()*I*J*H*K*S*p) == 1
    assert p.gcd(p.derivative()) == 1
    if eps:
        assert S.gcd(S.derivative()*L*p) == 1
    ip = inverse(F.derivative(), F)
    root = J*H*inverse(I*K, F) % F
    assert not (root**6*delta-p) % F
    ir = inverse(root, F)
    ip2 = inverse(81*z*p, F)
    linear = cols([L*U**2, L*U, L, -V**3, -V**2*U, -V*U**2, -U**3]).inv()
    av, au = 3*A*u**2+2*B*u+C, B*u**2+2*C*u+3*D
    frame = cols([av*u, av, au*u, au]).inv()

    def trace(v):
        return ((v % F)*F.derivative() % F)[23]/F[24]

    def velocity(dz, dm, db, dc, dn, dd, de):
        do = dc*u**2+dn
        dv = de-2*dd*U
        dq = -dz*g**3+dm*g**2+db*u*g+do
        rhs = -dq+L*g.derivative()*dd+Av*dv-Au*dd
        sol = linear*matrix([[rhs[j]] for j in range(7)])
        dh, dl, dr = (sol[j, 0] for j in range(3))
        dg = dh*U**2+dl*U+dr-dd*g.derivative()
        motion = frame*matrix([[sol[6-j, 0]] for j in range(4)])
        f11, f12, f21, f22 = (motion[j, 0] for j in range(4))
        dV, dU = dv+f11*V+f12*U, -dd+f21*V+f22*U
        dS = dq+L*dg
        assert dS == Av*dV+Au*dU
        dH = 2*(f11+f22)*H+Hv*dV+Hu*dU
        dL = -3*dz*g**2-6*z*g*dg+2*dm*g+2*m*dg+db*u
        dM = dm-3*dz*g-3*z*dg
        dI = 2*L*dL-3*dM*S-3*M*dS
        di = 2*m*dm+3*(dz*b+z*db)*u
        dy = 6*m*m*dm+9*(dz*m*b+z*dm*b+z*m*db)*u+54*dz*z*o+27*z*z*do
        dp = (12*i**2*di-2*y*dy)/(27*z*z)-2*dz/z*p
        dF = 6*(f11+f22)*delta*I**3+3*delta*I**2*dI-H**3*dp-3*H**2*dH*p
        du = -dF*ip % F
        eta = (2*i*(dy+y.derivative()*du)-3*y*(di+i.derivative()*du))*root*ip2 % F
        H1 = dh+h*dz/(3*z)-h*f11-l*f21
        L1 = dl+l*dz/(3*z)-h*f12-l*f22
        H2 = L1-4*d*H1-2*(r-h*eps-m/(3*z))*f21
        assert trace(eta) == 0 and trace(u*eta) == -2*z*H1
        assert trace(u**2*eta) == -2*z*H2
        if dd or de:
            q6 = -dz*h**3-3*z*h**2*dh
            term = (dr-l*dd)/eps if eps else z*0
            assert L(d)*term == eps*(3*A*de+eps*q6-B*dd)
            assert dr-l*dd == eps*term
            assert trace(du*ir) == 6*(term-dh)
            return trace(du*ir), H1, H2, du.gcd(F).degree()
        return H2

    vals = [velocity(*[scalar(int(t == j)) for t in range(7)]) for j in range(7)]
    vel, adj = vals[5:]
    assert not vel[3] and not adj[3]
    w1, w2 = (vel[0]*adj[i]-adj[0]*vel[i] for i in (1, 2))
    assert w1
    if not eps:
        assert w2*(l-2*d*h) == 2*w1*(r-h*d*d-m/(3*z))
    assert bool(w2) == bool(eps or r-h*d*d != m/(3*z))
    if not prime:
        assert (vel[0], adj[0]) == (-36, -scalar(3)/5)
    print("24 positions, center, deformation, transfers", d, eps, vel[0], adj[0])


def coeffs(prime, x, z, a):
    x, z, a, k = [nmod(j, prime) for j in [x, z, a, 5]]
    k /= 7
    w = z*z-4
    D = w-4*k*k*a
    assert a*(1+4*a)*w*D
    m = k*x+a*k*k*w/D
    b = k+2*a*k*k*(w+2*k)*x/D
    c = k*k*(1+a*(w+4*k))*x*x/D
    return z, m, b, c, 1+x**6


def septic(prime, coeff, roots, target):
    z, m, b, c, n = coeff
    e, f = (nmod(v, prime) for v in roots)
    u = nmod_poly([0, 1], prime)
    S, T = e*u+f, u+1
    I = m*m/(3*z)*T**4+b*S*T**3
    J = S**6+c*S**2*T**4+n*T**6+2*m**3/(27*z*z)*T**6+m*b/(3*z)*S*T**5
    U = I[1]**2+12*z*u*(J[1]+u*I[0])
    V = 2*I[1]*I[3]+12*z*u*(J[3]+u*I[2]-z*u**3)
    W = I[3]**2+12*z*u*(J[5]+u*I[4])
    F, rem = divmod(V**2-4*U*W, u)
    assert not rem and F[0] and F.degree() == 7 and F.gcd(F.derivative()*U*W) == 1
    d, eps = (e+f)/2, (e-f)**2/4
    found = False
    for L, _ in F.roots():
        if U(L)**((prime-1)//2) != 1:
            continue
        j = U(L).sqrt()
        for v in [j, -j]:
            H = (I[1]+v+(I[3]+V(L)/(2*v))*u**2)/(6*z*L)
            r = H+L*u
            P = -z*r**3+I*r+J
            assert not P[5] and not P[3] and not P[1]
            g = (r[2]*(f-u)**2+r[1]*(u-e)*(f-u)+r[0]*(u-e)**2)/(f-e)**2+m/(3*z)
            row = d, eps, g[2], g.derivative()(d), g(d)
            found |= row == target
    assert found


def modular(prime, base, roots, generic, contact, h0):
    coeff = coeffs(prime, *base)
    generic = tuple(nmod(v, prime) for v in generic)
    septic(prime, coeff, roots, generic)
    check(prime, coeff, generic)
    check(prime, coeff, tuple(nmod(v, prime) for v in contact))
    z, m, b, c, n = coeff
    h = nmod(h0, prime)
    check(prime, coeff, (z*0, c/(m*h*h), h, z*0, z*0), True)


if __name__ == "__main__":
    check(None, tuple(map(fmpq, (2, 1, 6, -2, -26))), tuple(map(fmpq, (1, 3, 1, 1, 2))))
    check(1009, coeffs(1009, 2, 3, 1), tuple(nmod(v, 1009) for v in (0, 0, 439, 52, 996)))
    modular(1009, (2, 3, 1), (2, 3), (507, 757, 322, 569, 735), (3, 0, 671, 815, 155), 881)
    modular(1013, (1, 4, 2), (1, 2), (508, 760, 518, 412, 783), (1, 0, 290, 553, 267), 736)
