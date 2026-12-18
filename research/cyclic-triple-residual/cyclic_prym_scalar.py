"""Exact algebra checks for cyclic-prym-scalar.md.

Python 3.10+, SymPy and PyYAML. Prepared with OpenAI Codex assistance.
"""

from pathlib import Path

import sympy as sy
import yaml


def zero(expr):
    assert sy.cancel(expr) == 0, expr


def pencil():
    rec = yaml.safe_load((Path(__file__).resolve().parents[2]
                          / "data/cyclic-triple-residual/instance.rec").read_text())
    u, v, T, x, y, w = Z = sy.symbols("u v T x y w")
    names = "X0 X1 X2 Y0 Y1 Y2".split()
    F, A = (sy.sympify(rec[key], locals=dict(zip(names, Z))) for key in ("F", "A"))
    k = sy.Rational(5, 7)
    a, b, c, j, q = coords = u**3, u*y*w, v*x*y, x/y, v**3
    B = b**6*j**3/(a**2*c**3)
    C = a**2+k*(a*c+b*c/j+b**2*j)
    N = c**3*(j**3+j**(-3))
    zero(F-T**6-k*(a+b+c)*T**3-(q**2+B*q+C+N/q))
    zero(A*u*v*x*y*w-a*b*c**2*j**2/v)
    zero(u*v*w/(2*A)-b*q/(2*a*c**2*j))
    spatial = (u, v, x, y, w)
    J = sy.Matrix([[sy.cancel(z*f.diff(z)/f) for z in spatial] for f in coords])
    assert abs(J.det()) == 18
    print("Fixed pencil, logarithmic determinant 18, density and two labels")


def reconstruct():
    z = sy.symbols("t")
    f, g, R, rho = (sy.Function(h)(z) for h in ("f", "g", "R", "rho"))

    def D(h):
        return h.diff(z)+rho*h

    source = 6*D(f)-6*z*D(g)-g
    residual = 18*z*(z-1)*D(D(R))+(15*z-6)*D(R)-R-source
    p = (z, z-1)
    beta = [i*(R-g)-3*z*(z-1)*D(R) for i in p]
    r = [o+b for o, b in zip((f, f-g), beta)]
    e = [-2*b/(3*i) for b, i in zip(beta, p)]
    zero(r[0]-r[1]-R)
    div = [4*D(r[i])+2*residual/3+5*e[i] for i in range(2)]
    zero(div[0]-(e[0]-e[1]))
    zero(div[1]+2*div[0])
    for i, goal in enumerate((f, f-g)):
        zero(r[i]+6*e[i]*p[i]/4-goal)
    print("Directional and divergence reconstruction with a free density")


def green():
    t, s, v = sy.symbols("t s v")

    def op(z, f):
        return 18*z*(z-1)*f.diff(z, 2)+(15*z-6)*f.diff(z)-f

    G = sy.Function("G")(s)
    B = (21*s-12)*G-18*s*(s-1)*G.diff(s)
    U = 18*s*(s-1)*G/(t-s)**2+B/(t-s)
    zero(op(t, G/(t-s))-U.diff(s)-op(s, G)/(t-s))
    m = -4*v**3*(v**3+1)

    def ds(h):
        return h.diff(v)/m.diff(v)

    g = v**2
    zero(18*m*(m-1)*ds(ds(g))+(15*m-6)*ds(g)-g)
    assert sy.residue(g*m.diff(v)/(-8-m), v, 1) == -1
    print("Moving kernel for arbitrary weight and algebraic homogeneous solution")


def field_samples():
    """Differentiate the moving solution back in the original coordinates."""
    u, v, T, x, y, w = Z = sy.symbols("u v T x y w")
    S = (u, v, x, y, w)
    k = sy.Rational(5, 7)
    A = u**3*x**3
    L = k*(u**3+u*y*w+v*x*y)
    F = (T**6+L*T**3+sum(z**6 for z in S)
         +k*(u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w))
    co = (u**3, u*y*w, v*x*y, x/y, v**3)
    K = sy.Matrix([[sy.cancel(z*f.diff(z)/f) for z in S] for f in co]).inv()
    a, b, j, q = Q = sy.symbols("a b j q")
    c = 1/k-a-b
    values = sy.Matrix([co[0]/L, co[1]/L, co[3], co[4]/L])
    t = 4*(q**2+b**6*j**3*q/(a**2*c**3)+a**2+k*(a*c+b*c/j+b**2*j)
           +c**3*(j**3+j**(-3))/q)
    s = -4*q*(q+1)
    # Use a separate coordinate vector and its Jacobian for each elementary
    # operation, keeping the chain rule in spatial variables through the end.
    zt, zs, ta, tq, sq = sy.symbols("zt zs ta tq sq")
    parts = (t, s, t.diff(a), t.diff(q), s.diff(q))
    P = (zt, zs, ta, tq, sq)
    R = ta*sq*q**2/(c*j*b*j*(zt-zs))
    psi = R*(18*zs*(zs-1)/(zt-zs)+21*zs-12-12*zs*(zs-1)/(q*sq))
    rad = sy.Matrix([3, 3, 3, 0, 3])
    lifts = []
    for p in (zt, zt-1):
        r = p*R+3*zt*(zt-1)*R/(zt-zs)
        e = -2*r/(3*p)
        dq = 2*psi/(3*sq)
        da = (4*r-tq*dq)/ta
        lifts.append(sy.Matrix([da/a, 0, -da/c, 0, dq/q])+e*rad)
    V = sy.Matrix.vstack(*lifts)
    W = sy.Matrix(parts)
    for pt in [(1, 2, 3, 4, 5, 6), (2, -3, 1, -2, 1, 4)]:
        at = dict(zip(Z, pt))
        ac = dict(zip(Q, values.xreplace(at)))
        atp = {**ac, **dict(zip(P, W.xreplace(ac)))}
        dv = sy.Matrix.vstack(sy.eye(4), W.jacobian(Q).xreplace(ac))*values.jacobian(S).xreplace(at)
        vals = V.xreplace(atp)
        jac = V.jacobian(Q+P).xreplace(atp)*dv
        # Linear Taylor polynomials contain every derivative needed below.
        dz = sy.Matrix([z-at[z] for z in S])
        y0 = vals+jac*dz
        z1, z2 = [A/L**2*sy.diag(*S)*K*y0[i:i+5, :] for i in (0, 5)]
        w1 = 2*(z1-z2)/L
        field = dict(zip(S, z1+T**3*w1))
        field[T] = -T*sum(w1[i]*L.diff(z) for i, z in enumerate(S))/6
        assert any(e.xreplace(at) != 0 for e in w1)
        zero(sum(field[z].xreplace(at)*F.diff(z).xreplace(at) for z in Z))
        zero(sum(field[z].diff(z).xreplace(at) for z in Z))
    print("Nonzero moving fields, original identities at two rational points")


def split():
    u, v, T, x, y, w = Z = sy.symbols("u v T x y w")
    N = v**6+x**6+y**6+w**6
    F = u**6+N+T**6+u**3*T**3
    A = T**3*u*v*w
    h = v*w/2
    t = 4*(1+N)
    block = (v, x, y, w)
    S = [z/(24*N) if z in block else sy.Integer(0) for z in Z]
    zero(sum(d*t.diff(z) for z, d in zip(Z, S))-1)
    zero(sum((h*d).diff(z) for z, d in zip(Z, S)))
    W = [8*h*d for d in S]
    U = [u*T**3*d for d in W]
    zero(sum(d*F.diff(z) for z, d in zip(Z, U))-A)
    zero(sum(d.diff(z) for z, d in zip(Z, U)))
    assert sy.gcd(F, N) == 1
    assert sy.gcd(F.subs({u: 1, v: 0, x: 0, y: 0, w: 0}),
                  6*T**5+3*T**2) == 1
    print("Split solution and original strict identities")


if __name__ == "__main__":
    pencil()
    reconstruct()
    green()
    field_samples()
    split()
