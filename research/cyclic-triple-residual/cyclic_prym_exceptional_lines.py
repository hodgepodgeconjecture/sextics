"""A del Pezzo line, its elliptic lift and all 26 normal velocities.

Run with Python 3.10+ and python-flint 0.9. This checks the finite
identities, not the Hodge comparison. Prepared with OpenAI Codex assistance.
"""

from itertools import product

from flint import nmod, nmod_mat, nmod_mpoly_ctx, nmod_poly


PRIME = 13
PREC = 26
K = 5*pow(7, -1, PRIME) % PRIME
E, T = nmod_mpoly_ctx.get(("e", "t"), PRIME).gens()


def seed():
    k = nmod(K, PRIME)
    t = nmod_poly([0, 1], PRIME)
    j, z, nu, s, c = (nmod(i, PRIME) for i in (6, 4, 8, 9, 5))
    assert z == j+1/j and nu == j-1/j
    x = s*t+c
    w = nu**2
    C, h = 1+k*k/w, 1+2*k/w
    r = t*t+10*t+10
    P = 9*t**3+9*t**2+t+1
    B = k*(r+h*x*t)
    Q = t**6+x**6+1+k*k*x*x*t*t/w-z*r**3+k*x*r*r+k*t*r
    assert not C*P**2+B*P+Q
    V = 2*C*P+B
    U = -3*z*r**2+2*k*x*r+k*t+k*P
    gx = 6*x**5+2*k*k*x*t*t/w+k*r*r+k*h*t*P
    assert V == 12*t**3+2*t*t+5*t+6
    assert U == t**4+4*t**3+4*t*t+4*t+5 and U.gcd(V) == t**0
    L = k*(P+t*x)
    disc = (j*L/nu)**2-4*j*r**3
    assert disc.degree() == 6 and 1+s**6 != 0
    assert disc.gcd(disc.derivative()) == r.gcd(L) == P.gcd(disc) == t**0

    def velocity(H):
        dr = (-H*U.xgcd(V)[1]) % V
        dP, rem = divmod(-H-U*dr, V)
        assert not rem and dP.degree() <= 3
        return dr, dP

    a, b, d, g, J, m = (nmod(i, PRIME) for i in (6, 7, 12, 8, 9, 6))
    assert P == P[3]*(t-a)*(t-b)*(t-d)
    assert g == (b-a)/(d-b) and J == g*(d-a)
    assert m**3 == -P[3]*J**2*(d-b)

    def dg(dP):
        da, db, dd = (-dP(u)/P.derivative()(u) for u in (a, b, d))
        return ((1+g)*db-da-g*dd)/(d-b)

    rc, Pc = velocity(gx)
    rs, Ps = velocity(t*gx)
    kappa = rc[2]/V[3]
    assert rc == t**2+9*t+9 and kappa == 12
    assert t*rc-rs == kappa*V and t*Pc-Ps == -kappa*U
    assert dg(Pc) == 6

    def transform(poly, degree):
        return sum(poly[i]*(d*g*t+a)**i*(g*t+1)**(degree-i)
                   for i in range(degree+1))

    assert transform(P, 3) == m**3*t*(t-1)
    delta = -P.resultant(P.derivative())/P[3]
    scale = -J/(m**4*P[3]**2*(d-b)**2)
    assert delta == 1 and scale == 9 and scale**6 == 1/delta**5
    values = []
    for M in (t*x, t, r):
        dr, dP = velocity(M*V)
        assert not dr and dP == -M
        f = transform(M, 2)
        val = kappa*J*(2*f[0]+f[1]+2*f[2])/(nu*m**4)
        direct = (d-b)*(rc[2]*dg(dP)-dr[2]*dg(Pc))/(m*nu*V[3])
        q = rc[2]*dP-dr[2]*Pc
        assert val == direct == scale*ell(list(P), [q[i] for i in range(3)])/(nu*V[3])
        values.append(int(val))
    assert values == [2, 3, 10]
    print("Coprime section derivatives, leading velocity and coefficient", rc[2], kappa)
    print("Three product coefficients", *values)


def ell(p, q):
    p0, p1, p2, p3 = p
    return (2*(p2**2-3*p3*p1)*q[0]+(9*p3*p0-p1*p2)*q[1]
            + 2*(p1**2-3*p0*p2)*q[2])


def trunc(q):
    return q.context().from_dict({a: b for a, b in q.to_dict().items() if a[0] < PREC})


def coefficient(q, l):
    return q.context().from_dict({(i, 0): b for (i, j), b in q.to_dict().items() if j == l})


def inverse(q):
    # q is a series in e alone.
    coeff = q.to_dict()
    f = nmod_poly([int(coeff.get((i, 0), 0)) for i in range(PREC)], PRIME)
    assert f[0]
    series = f.inverse_series_trunc(PREC)
    out = q.context().from_dict({(i, 0): v for i, v in enumerate(series)})
    assert trunc(q*out) == 1
    return out


def row(H, i):
    coeff = H.to_dict()
    return [int(coeff.get((i, j), 0)) for j in range(7)]


def arc():
    t = T
    j = 6+E
    z = j+inverse(j)
    iw = inverse((j-inverse(j))**2)
    C, h = 1+K*K*iw, 1+2*K*iw
    s, c = 9+E, 5+E
    x = s*t+c
    r, P = t*t+10*t+10, 9*t**3+9*t**2+t+1

    def equation():
        return trunc(C*P**2+K*(r+h*t*x)*P+t**6+x**6+1+K*K*t**2*x**2*iw
                     - z*r**3+K*x*r**2+K*t*r)

    def jacobian():
        return trunc(-3*z*r**2+2*K*x*r+K*t+K*P), trunc(2*C*P+K*(r+h*t*x))

    U, V = jacobian()
    basis = [U*t**i for i in range(3)]+[V*t**i for i in range(4)]
    mi = nmod_mat([row(q, 0) for q in basis], PRIME).inv()
    mons = [1, t, t*t, 1, t, t*t, t**3]

    def lift(H, i):
        v = (-nmod_mat([row(H, i)], PRIME)*mi).tolist()[0]
        return [sum(int(v[b])*mons[b]*E**i for b in g) for g in (range(3), range(3, 7))]

    assert not any(row(equation(), 0))
    for i in range(1, PREC):
        dr, dP = lift(equation(), i)
        r += dr
        P += dP
    assert not equation()
    U, V = jacobian()

    def solve(H):
        a, b = 0*E, 0*E
        H = trunc(H)
        for i in range(PREC):
            x1, y1 = lift(H, i)
            a += x1
            b += y1
            H = trunc(H+U*x1+V*y1)
        assert not H
        return a, b

    gx = trunc(6*x**5+K*h*t*P+K*r**2+2*K*K*t**2*iw*x)
    rc, Pc = solve(gx)
    p = [coefficient(P, i) for i in range(4)]
    rows = []
    for i, j1, l, b, y, o in product(range(5), repeat=6):
        if i+j1+l+b+y+o != 6 or (i+2*o) % 3 or (b+o+y) % 2 != 1 or l % 3 != 1:
            continue
        H = r**min(i, o)*t**j1*x**b*P**((l-1)//3)
        if i != o:
            assert abs(i-o) == 3
            H *= K*(P+t*x)*(2 if i > o else -z)*iw
        H = trunc(H)
        assert H.degrees()[1] <= 5
        dr, dP = solve(H)
        q = trunc(coefficient(rc, 2)*dP-coefficient(dr, 2)*Pc)
        assert coefficient(q, 3) == 0
        f = trunc(ell(p, [coefficient(q, j) for j in range(3)])).to_dict()
        rows.append([int(f.get((a, 0), 0)) for a in range(PREC)])
    mat = nmod_mat(rows, PRIME)
    assert len(rows) == PREC and mat.det() == 3
    print("Normal motions, rank and determinant", mat.rank(), mat.det())


if __name__ == "__main__":
    seed()
    arc()
