"""Moving osculation on the discriminant cover.

Use Python 3.10 or later with python-flint 0.9.
The tests use rational and prime field arithmetic.
Prepared with OpenAI Codex assistance.
"""

from flint import fmpq, fmpq_mat, fmpq_poly, nmod, nmod_mat, nmod_poly

PRIME = 1009


def num(a):
    return nmod(int(a), PRIME)


def poly(values):
    return nmod_poly(values, PRIME)


s = poly([0, 1])
A, B, C = map(num, (1, 2, 3))


def inverse(a, modulus):
    g, v, _ = a.xgcd(modulus)
    assert g == 1
    return v


def disc(S, L, M, N):
    return M**2*L**2-4*N*L**3-4*M**3*S-27*N**2*S**2+18*N*M*L*S


def jet(d, r, s, A, B, C):
    # Here s denotes an increment at d.
    t = s+d
    g = 0*s+r
    f = -3*r**2+2*A*r+B*d
    assert f
    for j in range(1, 6):
        h = -g**3+g**2*A+g*t*B+t**6+t**2*C+1
        assert not h.truncate(j)
        if j < 5:
            g += s**j*(-h[j]/f)
    return g


def packet(d, r, fourth=False, shape=(A, B, C)):
    A, B, C = shape
    rational = isinstance(d, fmpq)
    make = fmpq_poly if rational else poly
    scalar = fmpq if rational else num

    def matrix(rows):
        if rational:
            return fmpq_mat(rows)
        return nmod_mat([[int(a) for a in row] for row in rows], PRIME)

    s = make([0, 1])
    h = jet(d, r, s, A, B, C)
    if fourth:
        assert not h[3] and h[4]
    # Now s denotes 1/(t-d).
    g = make([h[2], h[1], h[0]])
    v = 1+d*s
    L = -3*g**2+2*g*s**2*A+s**3*v*B
    M, N = s**2*A-3*g, make([-1])
    S = -g**3+g**2*s**2*A+g*v*s**3*B+v**6+v**2*s**4*C+s**6
    assert S.degree() == (2 if fourth else 3)
    D = disc(*[S[i] for i in range(4)])
    assert D
    I = L**2-3*M*S
    J = 2*L**3-9*L*M*S+27*N*S**2
    H = S.derivative()**2-scalar(3)/2*S*S.derivative().derivative()
    K = 2*S.derivative()*H-3*S*H.derivative()
    p = disc(S, L, M, N)
    F = I**3*D-p*H**3
    fp = F.derivative()
    assert 27*S**2*F == J**2*H**3-I**3*K**2
    assert [v.degree() for v in (p, I, J, H, K, F)] == [12, 8, 12, 2, 3, 24]
    assert S.gcd(L) == 1 and F[0] and F.gcd(fp*I*J*H*K*S*p) == 1
    assert p.gcd(p.derivative()) == 1
    if not d:
        assert D and S.gcd(I*J*H*K) == 1
    k = J*H*inverse(I*K, F) % F
    assert not (k**6*D-p) % F
    a = I*H*K*(2*I*J.derivative()-3*I.derivative()*J)+27*S*I**2*J*D-54*S*L*F
    U, rem = divmod(a, 162*S**2)
    assert not rem and U.degree() <= 22 and not (6*U-k*fp) % F
    cols = [S.derivative(), s*S.derivative(), s**2*S.derivative()-3*s*S, -3*S]
    mat = matrix([[y[i] for y in cols] for i in range(4)])
    assert mat.det()**2 == 9*D**2

    def trace(z):
        return (fp*z % F)[23]/F[24]

    t = d+inverse(s, F)
    ie = A**2+3*B*t
    je = (2*A**3+9*A*B*t+27*(t**6+C*t**2+1)) % F
    raw = p*inverse(s**12, F) % F
    y = k*inverse(s**2, F) % F
    assert not (4*ie**3-je**2-27*raw) % F

    def differentiate(a, b, c, nd):
        # Contact jet velocity at fixed center, then correction for motion.
        t0 = d+s
        dh = (a*h**2+b*t0*h+c*t0**2)*inverse(-3*h**2+2*A*h+B*t0, s**4)
        dh = -dh.truncate(4)
        if fourth and not nd:
            nd = -dh[3]/(4*h[4])
        dg = dh+nd*h.derivative()
        dg = make([dg[2], dg[1], dg[0]])
        dL = (-6*g+2*A*s**2)*dg+B*s**4*nd+2*a*g*s**2+b*v*s**3
        dM = -3*dg+a*s**2
        dS = dg*L+(6*s*v**5+g*B*s**4+2*v*C*s**5)*nd
        dS += a*g**2*s**2+b*v*g*s**3+c*v**2*s**4
        assert dS.degree() <= 3
        if fourth and (a or b or c):
            assert dS.degree() <= 2
        # Interpolation of the differential of the homogeneous quartic.
        def first(values):
            u0, u1, u2, u3 = values
            return (u0-8*u1+8*u2-u3)*(scalar(1)/12)
        offsets = (-2, -1, 1, 2)
        dD = first([disc(*[(S+i*dS)[j] for j in range(4)]) for i in offsets])
        dp = first([disc(S+i*dS, L+i*dL, M+i*dM, N) for i in offsets])
        dI = 2*L*dL-3*dM*S-3*M*dS
        dH = 2*S.derivative()*dS.derivative()
        dH -= scalar(3)/2*(S*dS.derivative().derivative()+dS*S.derivative().derivative())
        dF = 3*I**2*dI*D+I**3*dD-dp*H**3-3*p*H**2*dH
        ds = -dF*inverse(fp, F) % F
        dt = (nd-ds*inverse(s**2, F)) % F

        # Direct traces of dt/Y and t^j dt/Y^5, with the common root removed.
        invy = inverse(y, F)
        m0 = trace(dt*invy)
        m1 = [trace((t**j % F)*dt*(invy**5 % F)) for j in range(9)]
        if not (a or b or c):
            assert dS+s**2*S.derivative() == 6*s*S+3*h[3]*L
            assert m0 == -18*h[3]
            if not d:
                assert dt.gcd(F) == 1

        # Absolute elliptic moments at all 24 roots.
        die = 2*A*a+3*b*t+3*B*dt
        dje = 6*A**2*a+9*(a*B+A*b)*t+9*A*B*dt
        dje += 27*(6*t**5*dt+c*t**2+2*C*t*dt)
        eta = (2*ie*dje-3*je*die)*y*inverse(81*raw, F) % F
        moments = [trace(t**j*eta) for j in range(3)]
        rhs = matrix([[-dS[i]] for i in range(4)])
        r0, r1, r2, e0 = (mat.inv()*rhs).entries()
        V, e = make([r0, r1, r2]), make([e0, r2])
        assert not dS+V*S.derivative()-3*e*S
        change = dM+V*M.derivative()-3*e*M-2*g*(-3*e*N)
        # Substitute 1/(t-d) and clear its fourth power.
        assert change.degree() <= 4
        g1 = sum(change[i]*(s-d)**(4-i) for i in range(5))
        assert moments[0] == 0
        assert 3*moments[1] == 2*g1[4]
        assert 3*moments[2] == 2*g1[3]
        return [m0]+m1, g1[3], nd
    vec, val, _ = differentiate(scalar(0), scalar(0), scalar(0), scalar(1))
    if fourth:
        horiz = [differentiate(*[scalar(i == j) for i in range(4)])[1:] for j in range(3)]
        if rational:
            assert h == make([2, 1, fmpq(-1, 6), 0, fmpq(11, 144)])
            assert horiz == [(fmpq(-27006991488, 898500625), fmpq(-3096, 6875)),
                             (fmpq(-625898016, 16336375), fmpq(-72, 125)),
                             (fmpq(1881970848, 35940025), fmpq(216, 275))]
        else:
            assert horiz == [(830, 154), (689, 152), (106, 482)]
    return vec, val


def norms(d):
    # s now represents a root of the monic trigonal equation at d.
    q = s**3-A*s**2-B*d*s-(d**6+C*d**2+1)
    den = q.discriminant()
    if not den:
        return None
    y = inverse(-q.derivative(), q)
    u = -(B*s+6*d**5+2*C*d)*y % q
    r = A-3*s
    w = -((r*u**2+B*u+15*d**4+C)*y) % q
    j = -((2*r*u*w-u**3+B*w+20*d**3)*y) % q
    a = 1-w**3
    b = 6*d-3*u*w**2
    c = 15*d**2-3*u**2*w+r*w**2
    e = 20*d**3-u**3+2*r*u*w+B*w
    D = disc(a, b, c, e) % q
    return q.resultant(j)*den**5, q.resultant(D)*den**27


def interpolate(values):
    f = s*0
    g = f+1
    for t, v in values:
        f += g*((v-f(t))/g(t))
        g *= s-t
    return f


def verify():
    packet(fmpq(0), fmpq(2), True, (fmpq(7, 4), fmpq(5, 2), fmpq(11, 12)))
    print("Rational fourth contact with three nonzero coefficients")
    out = []
    for i, j in [(0, 101), (1, 641), (2, 863), (2, 723), (2, 433),
                 (4, 29), (5, 608), (5, 218)]:
        vec, _ = packet(num(i), num(j))
        out.append(vec)
    mat = nmod_mat([v[2:] for v in out], PRIME)
    assert mat.det() == 532 and out[0][0] == 724
    print("Vertical value 724, opposite minor 532")

    vec, _ = packet(num(468), num(709), True)
    assert vec[0] == 0
    print("Fourth contact and horizontal coefficients 830 689 106")

    table = []
    for j in range(340):
        pair = norms(num(j))
        if pair:
            table.append((num(j), *pair))
    assert len(table) > 288
    p = disc(s**6+s**2*C+1, s*B, poly([A]), poly([-1]))
    f, g = [interpolate([(t, x[i]) for t, *x in table]) for i in range(2)]
    assert (p.degree(), f.degree(), g.degree()) == (12, 48, 288)
    assert not f(468) and f[48] == 611 and g[288] == 264
    h = p*f*g
    assert h.gcd(h.derivative()) == 1
    print("Squarefree product in degrees 12 48 288")


if __name__ == "__main__":
    verify()
