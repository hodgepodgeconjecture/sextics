"""Check the reflection, the cubic quotient and both sides of its moving trace.

Python 3.10+, SymPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import nmod, nmod_mat, nmod_poly
import sympy as sy


def discriminant(a, b, c, d):
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def hessian(a, b, c, d):
    return b**2-3*a*c, b*c-9*a*d, c**2-3*b*d


def polarized(H, e, f, a, b):
    return 2*H[0]*e*a-H[1]*(e*b+f*a)+2*H[2]*f*b


def identities():
    V, N, M, L, S, W, F = sy.symbols("V N M L S W F")
    delta = discriminant(N, M, L, S)
    A = N*V**3+M*V**2+L*V+S
    h, r, I = hessian(N, M, L, S)
    H = h*V**2+r*V+I
    K = 3*A*sy.diff(H, V)-2*H*sy.diff(A, V)
    J = 2*L*I-3*S*r
    assert sy.expand(4*H**3-K**2-27*delta*A**2) == 0
    assert sy.expand(K.subs(V, 0)+J) == 0
    assert sy.expand(3*K*sy.diff(H, V)-2*H*sy.diff(K, V)+27*delta*A) == 0
    P0 = 2*((L*L+I)*W-3*S*L*F)
    P1 = -2*L*W+3*S*F
    assert sy.expand(9*S*S*(2*h*W-r*F)-I*P0-J*P1) == 0
    b0, b1, f0, f1, x, y, z = sy.symbols("b0 b1 f0 f1 x y z")
    a = 1
    H = hessian(a, -x-y-z, x*y+y*z+z*x, -x*y*z)
    rhs = sum((b0+b1*i)*(f0+f1*i)*(j-k)**2
              for i, j, k in [(x, y, z), (y, z, x), (z, x, y)])
    assert sy.expand(polarized(H, b0, b1, f0, f1)-rhs) == 0
    print("Cubic identities and polarized interpolation OK")


def inverse(v, f):
    g, a, _ = v.xgcd(f)
    assert g == 1
    return a


def evaluate(P, U):
    return sum(c*U**j for j, c in enumerate(P.coeffs()))


def check(p, values, level):
    def number(i):
        return nmod(i, p)

    def poly(*v):
        return nmod_poly(list(v), p)

    z, s, h, c, d, l, r = map(number, values)
    k = number(5)/7
    t = number(level)
    U = poly(0, 1)
    w = z*z-4
    H = 1+2*k/w
    n = k*k/w
    A = 1+n
    u = U+d
    x = s*U+c
    g = h*U**2+l*U+r
    D = h+H*s
    E = r+H*c*d
    B = g+H*x*u
    assert B == D*U**2+E
    C = -z*g**3+k*x*g**2+k*u*g+u**6+x**6+1+n*x**2*u**2
    assert C[1] == C[3] == C[5] == 0
    assert z*w*A*D*C[6]*(1+s**6)*t*(k*k+4*A*t)

    # Derivatives of the reflection with respect to s, h, z.
    cu = k*g+6*u**5+2*n*x**2*u
    cx = k*g**2+6*x**5+2*n*x*u**2
    cg = -3*z*g**2+2*k*x*g+k*u
    cz = -g**3-(2*z*n/w)*x**2*u**2
    Hz = -4*k*z/w**2
    columns = [cx, cu, cg*U, cg, cx*U, cg*U**2, cz]
    rows = [[H, H*s, 1, 0, H*d, 0, Hz*(c+s*d)]]
    rows.extend([P[i] for P in columns] for i in (1, 3, 5))
    jac = nmod_mat([row[:4] for row in rows], p)
    velocities = (-jac.inv()*nmod_mat([row[4:] for row in rows], p)).transpose()
    changes = []
    shapes = []
    C0 = poly(C[0], C[2], C[4], C[6])
    base = -E/D
    V = U+base
    vals = evaluate(C0, V)
    g0, g1, g2, g3 = [vals[j] for j in range(4)]
    assert g0*g1*g2*g3
    for direction, (dc, dd, dl, dr) in enumerate(velocities.tolist()):
        ds, dh, dz = (int(i == direction) for i in range(3))
        du, dx, dg = poly(dd), ds*U+dc, dh*U**2+dl*U+dr
        dC = cu*du+cx*dx+cg*dg+cz*dz
        dB = dg+H*(x*du+u*dx)+dz*Hz*x*u
        assert dC[1] == dC[3] == dC[5] == dB[1] == 0
        db = -(dB[0]+base*dB[2])/D
        dv = evaluate(poly(dC[0], dC[2], dC[4], dC[6]), V)
        dv += vals.derivative()*db
        a0, a1, a2, a3 = [dv[j]/vals[j] for j in range(4)]
        shapes.append([2*dB[2]/D+a0-2*a1+dz*2*z*n/(w*A),
                       a2+a0-2*a1, a3+2*a0-3*a1])
        changes.append((du, dx, dg))
    shape = nmod_mat(shapes, p).det()
    assert shape
    (us, xs, gs), (uh, xh, gh) = changes[:2]
    density = ((xs-s*us)*(gh-g.derivative()*uh)
               -(xh-s*uh)*(gs-g.derivative()*us))
    assert density.degree() == 3 and density[3] == 1

    # The level is an indeterminate in this block.
    delta = discriminant(poly(C[6]), C[4]+D*D*U, C[2]+2*D*E*U, C[0]+E*E*U)
    branch = U*(k*k+4*A*U)*delta
    assert delta.degree() == 3 and branch.gcd(branch.derivative()) == 1

    # From here on the indeterminate is the line variable.
    a, b = poly(-z), k*x+t
    q1 = k*u+2*t*H*x*u
    q0 = u**6+x**6+1+n*x**2*u**2+t*(H*x*u)**2
    S = C+t*B**2
    L, M = 3*a*g**2+2*b*g+q1, 3*a*g+b
    _, R, I = hessian(a, M, L, S)
    J = 2*L*I-3*S*R
    disc = discriminant(a, b, q1, q0)
    assert 4*I**3-J**2 == 27*S**2*disc
    A3, A2, A1, A0 = (S[i] for i in (6, 4, 2, 0))
    star = discriminant(A3, A2, A1, A0)
    assert star and star == delta(t)
    P = poly(A0, A1, A2, A3)
    HH = poly(*reversed(hessian(A3, A2, A1, A0)))
    KK = 3*P*HH.derivative()-2*P.derivative()*HH
    Y, Z = evaluate(HH, U**2), evaluate(KK, U**2)
    f = star*I**3-disc*Y**3
    assert 27*f*S**2 == J**2*Y**3-I**3*Z**2
    assert S.degree() == 6 and S.gcd(S.derivative()*L) == 1
    assert f.degree() == 24 and f.gcd(f.derivative()*I*J*Y*Z*S*disc) == 1
    ik = inverse(J*Y, f)*I*Z % f
    assert (ik**6*disc) % f == poly(star)
    invd = inverse(f.derivative(), f)

    def variation(du, dx, dg, dt=0):
        # Differentiate coefficients at fixed U, then move U.
        db = k*dx+dt
        dc = k*du+2*t*H*(u*dx+x*du)+2*dt*H*x*u
        do = (6*(u**5*du+x**5*dx)
              + 2*(n+t*H**2)*x*u*(x*du+u*dx)+dt*(H*x*u)**2)
        dM = db+3*a*dg
        dS = L*dg+db*g**2+dc*g+do
        dL = 2*M*dg+2*db*g+dc
        dI = 2*L*dL-3*(dM*S+M*dS)
        dd = (2*b*q1**2*db+2*b**2*q1*dc-12*a*q1**2*dc
              -12*b**2*q0*db-4*b**3*do-54*a**2*q0*do
              +18*a*(db*q1*q0+b*dc*q0+b*q1*do))
        i, j, m, v = (dS[i] for i in (6, 4, 2, 0))
        assert dS[1] == dS[3] == dS[5] == 0
        dY = poly(2*A1*m-3*(j*A0+A2*v), 0, j*A1+A2*m-9*(A3*v+i*A0),
                  0, 2*A2*j-3*(A3*m+i*A1))
        dst = (2*A2*A1**2*j+2*A2**2*A1*m-4*i*A1**3-12*A3*A1**2*m
               -12*A2**2*A0*j-4*A2**3*v-54*A3*i*A0**2-54*A3**2*A0*v
               +18*(i*A2*A1*A0+A3*j*A1*A0+A3*A2*m*A0+A3*A2*A1*v))
        df = 3*I**2*dI*star+I**3*dst-dd*Y**3-3*disc*Y**2*dY
        return -df*invd % f

    ds = variation(us, xs, gs)
    dh = variation(uh, xh, gh)
    dt = variation(poly(0), poly(0), poly(0), 1)
    jacobian = ((us+ds)*(xh+s*dh)-(uh+dh)*(xs+s*ds)) % f
    assert jacobian.gcd(f) == dt.gcd(f) == 1
    K = polarized(hessian(a, b, q1, q0), H*x*u, 1, 1, 0)
    answer = (K*ik**5*jacobian*f.derivative() % f)[23]/f[24]
    target = polarized(hessian(A3, A2, A1, A0), E, D, density[1], 1)
    assert target and answer == 6*target
    print(p, "Jacobian", jac.det(), "log shapes", shape, "density", density)
    print("level", level, "24 moving positions, trace", answer, "target", target)


if __name__ == "__main__":
    identities()
    check(31, (3, 1, 1, 27, 9, 29, 1), 1)
    check(67, (3, 1, 2, 17, 58, 28, 18), 1)
