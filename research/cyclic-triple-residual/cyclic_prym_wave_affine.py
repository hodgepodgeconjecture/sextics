"""Sections with an affine sixth power.

Differentiate the 30 moving positions in their finite algebra.
Python 3.10+ with python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import fmpq, fmpq_poly, nmod, nmod_poly

from cyclic_prym_wave_reciprocal import coeffs, inverse


def check(u, coeff, data):
    z, m, b, c, n = coeff
    alpha, beta, h, l, r, s = data
    g = h*u**2+l*u+r
    B = alpha*u+beta
    E = B**6
    o = u**6+c*u**2+n
    S = -z*g**3+m*g**2+b*u*g+o
    a = (S[5]-E[5])/(2*s)
    d = (S[4]-E[4]-a*a)/(2*s)
    e = (S[3]-E[3]-2*a*d)/(2*s)
    A = s*u**3+a*u**2+d*u+e
    assert S == A**2+E
    L = -3*z*g**2+2*m*g+b*u
    M = m-3*z*g
    I = L**2-3*M*S
    J = 2*L**3-9*L*M*S-27*z*S**2
    H = A*A-3*E
    K = 2*A*(A*A+9*E)
    delta = -4*E
    i = m**2+3*z*b*u
    y = 2*m**3+9*z*m*b*u+27*z**2*o
    p = (4*i**3-y**2)/(27*z**2)
    assert 4*I**3-J**2 == 27*p*S**2 and 4*H**3-K**2 == 27*delta*S**2
    F = delta*I**3-p*H**3
    assert S.gcd(S.derivative()*L*p*B) == p.gcd(p.derivative()) == 1
    assert F.degree() == 30 and F.gcd(F.derivative()*B*I*J*H*K*S*p) == 1
    assert (B*J*H).gcd(I*K) == 1
    ip = inverse(F.derivative(), F)
    root = B*J*H*inverse(I*K, F) % F
    assert not (-4*root**6-p) % F
    ip2 = inverse(81*z*p, F)
    iL = inverse(L, A)
    ir = inverse(root, F)
    chiu = B*A.derivative()-3*A*alpha
    U = B*I*H*K*(2*I*J.derivative()-3*I.derivative()*J)
    U += (54*L*F-27*I**2*J*delta)*S*chiu
    U, rem = divmod(U, 162*S**2)
    assert not rem and U.degree() <= 30 and not (6*U-root*F.derivative()) % F

    def trace(v):
        return ((v % F)*F.derivative() % F)[29]/F[30]

    def velocity(dz, dm, db, dc, dn, da, dbeta):
        dB = da*u+dbeta
        dE = 6*B**5*dB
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
        eta = (2*i*(dy+y.derivative()*du)-3*y*(di+i.derivative()*du))*root*ip2 % F
        dh = dg[2]+h*dz/(3*z)
        dl = dg[1]+l*dz/(3*z)
        v1 = (beta*dh-l*da)/s
        v2 = (beta*dl-l*dbeta-2*(r-m/(3*z))*da-a*v1)/s
        chi = B*dA-3*A*dB
        e0 = 6*(A.derivative()*dB-alpha*dA)
        change = chiu*(-dM-2*g*dz)+e0*(M+2*g*z)+chi*M.derivative()
        assert change.degree() <= 4 and change[4] == 9*z*v1
        assert change[3]-2*m*e0[3]/3 == 9*z*v2
        assert trace(eta) == 0 and trace(u*eta) == -6*z*v1
        assert trace(u**2*eta) == -6*z*v2
        if da or dbeta:
            value = trace(du*ir)
            if alpha:
                center = -beta/alpha
                assert value == 6*dg(center)/(alpha*A(center))
            else:
                assert value == -6*dg[2]/(s*beta)
            assert du.gcd(F) == 1
            return value, v1, v2
        return None

    vel, adj = [velocity(*[z*0+int(t == j) for t in range(7)]) for j in range(7)][5:]
    assert all(vel[0]*adj[i] != adj[0]*vel[i] for i in (1, 2))
    print("30 positions, slope and constant", alpha, beta, "independent transfers")


def rational(alpha, beta):
    u = fmpq_poly([0, 1])
    h, l, r, m, s, alpha, beta = map(fmpq, [1, 1, 2, 1, 2, alpha, beta])
    z = (1-alpha**6-s*s)/h**3
    g = h*u*u+l*u+r
    q0 = -z*g**3+m*g*g+u**6-(alpha*u+beta)**6
    a = q0[5]/(2*s)
    d = (q0[4]-a*a)/(2*s)
    e = (q0[3]-2*a*d)/(2*s)
    b = (2*d*e-q0[1])/(r-d*h/s)
    e += b*h/(2*s)
    A = s*u**3+a*u*u+d*u+e
    rem = A**2-q0-b*u*g
    assert rem.degree() <= 2 and not rem[1]
    check(u, (z, m, b, rem[2], rem[0]), (alpha, beta, h, l, r, s))


if __name__ == "__main__":
    for a0, b0 in [(2, 1), (1, 0), (0, 2)]:
        rational(a0, b0)
    for prime, pt in [(43, (1, 1, 21, 23, 24, 9)), (61, (1, 5, 27, 5, 11, 11)),
                      (67, (1, 2, 22, 52, 44, 22)), (103, (2, 3, 42, 1, 87, 16))]:
        check(nmod_poly([0, 1], prime), coeffs(prime, 2, 3, 1),
              tuple(nmod(v, prime) for v in pt))
