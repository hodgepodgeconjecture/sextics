"""Check the logarithmic residue transfer and two constructive examples.

Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_lines import SEEDS
from cyclic_prym_wave_targets import jet, labels


def divergence():
    # Dehomogenization and the closedness defect of the protected pencil.
    n, C, Wy, J = sp.symbols("n C Wy J")
    assert sp.expand(-(n+4)*Wy-(J-n*Wy)-2*(C-6*Wy)/3+J+2*C/3) == 0
    A, k, w = sp.symbols("A k w")
    a = A*w/(k**2*(w+4*A))
    D = w-4*a*k**2
    g6 = a.diff(A)**6/(a**4*(1+4*a)**5*D**3)
    g = sp.cancel(g6.diff(A)/(6*g6))
    rho = 4*(w+k**2)/(k**2*w)
    assert sp.cancel(g+2/(3*A)+5*rho/(6*(1+rho*A))) == 0
    P = sp.Function("P")(A)
    W = -(A-1)*P
    delta = W.diff(A)+W*g+2*P/3
    residue6 = (A-1)**2*P**6*g6
    assert sp.cancel(6*delta/W-residue6.diff(A)/residue6) == 0


def example():
    t, x, R, z, rho = sp.symbols("t x R z rho")
    g = sp.Function("g")(x, t, R)
    H = x-rho*t
    q = 1-z*R**3+H*g

    def field(a):
        return rho*a.diff(x)+a.diff(t)

    assert field(q).expand() == (H*field(g)).expand()
    # An exact characteristic-zero incidence on a nonconstant family.
    r = t+t**2
    b = 1+r
    G = 4*t**5+12*t**4+15*t**3+10*t**2+6*t+3
    assert (1-3*r**3+t*G-b**3).expand() == 0
    assert sp.gcd(b, r) == 1

    def row(f):
        return [f.expand().coeff(t, i) for i in range(7)]

    fields = [G]+[v*t**i for v in (-9*r**2, -3*b**2) for i in range(3)]
    jac = sp.Matrix([row(f) for f in fields])
    assert jac.det() == -59049

    def implicit(v):
        return -sp.Matrix([row(v)])*jac.inv()

    slope = implicit(t*G)
    move = implicit(G.diff(t))
    assert slope[0] == 0
    # At t=0 we have c_s=0 and H_t along the line is one.
    assert -slope[1]/(3*b.subs(t, 0)**2) == -move[3]/3 == sp.Rational(1, 9)
    print("Universal section at z=3, det and trace", jac.det(), -move[3]/3)


def diagonal():
    p, z, rho, s, c = 37, 2, 6, 1, 1
    t = nmod_poly([0, 1], p)
    r = nmod_poly([2, 2, 6], p)
    b = nmod_poly([32, 32, 13], p)
    x = s*t+c
    assert (rho**6+1) % p == 0 and b**3 == x**6+t**6+1-z*r**3
    assert b.gcd(r*b.derivative()) == 1
    H = x-rho*t
    P, rem = divmod(6*(rho*x**5+t**5), H)
    assert not rem
    dx = 6*x**5
    d = -3*z*r**2
    assert d.gcd(b) == 1
    fields = [dx]+[v*t**i for v in (d, -3*b**2) for i in range(3)]
    implicit, det = invert(fields, p)
    slope, move = implicit(t*dx), implicit(P)
    u = -c*pow(s-rho, -1, p) % p
    assert u == 15 and b(u) and r(u)
    du = -(u+slope[0])*pow(s-rho, -1, p) % p
    dr = nmod_poly(slope[1:4], p)(u)+r.derivative()(u)*du
    trace = -dr/(3*b(u)**2)
    assert trace == -move[3]/(3*b[2]**2) == 7 and det == 3
    print("Diagonal mod", p, "det and trace", det, trace)


def invert(fields, p):
    def row(g):
        assert g.degree() <= 6
        return [g[i] for i in range(7)]

    jac = nmod_mat([row(f) for f in fields], p)
    inv = jac.inv()

    def implicit(f):
        return [int(i) for i in (-nmod_mat([row(f)], p)*inv).entries()]

    return implicit, int(jac.det())


def residues(num, den, factor):
    # Sum at the entire factor with multiplicities in the denominator.
    rest, rem = divmod(den, factor)
    assert not rem
    one, inverse, _ = rest.xgcd(factor)
    assert one == 1
    n = factor.degree()
    return (num*inverse % factor)[n-1]/factor[n]


def pencil(seed):
    p, z, a, s, c, rr, bb, det, cs, _, S = seed
    t = nmod_poly([0, 1], p)
    r, b = nmod_poly(rr, p), nmod_poly(bb, p)
    x = s*t+c

    def inv(v):
        return pow(int(v), -1, p)

    k, w = 5*inv(7) % p, z*z-4
    D = (w-4*a*k*k) % p
    A = a*k*k*w*inv(D) % p
    h = (1+2*k*inv(w)) % p
    u = k*k*inv(w) % p
    L = r+h*x*t
    q0 = 1+x**6+t**6-z*r**3+k*x*r*r+k*t*r+u*x*x*t*t
    H = q0+L**2
    assert q0+A*L**2 == b**3
    assert H.degree() == 6 and H.gcd(r*b*H.derivative()) == 1
    dx = 6*x**5+k*r*r+2*u*x*t*t+2*A*h*t*L
    d = -3*z*r*r+2*k*x*r+k*t+2*A*L
    fields = [dx]+[v*t**i for v in (d, -3*b**2) for i in range(3)]
    implicit, determinant = invert(fields, p)
    slope, base = implicit(t*dx), implicit(L**2)
    assert det == determinant and slope[0] == cs
    rs = nmod_poly(slope[1:4], p)
    rA = nmod_poly(base[1:4], p)
    N = (A-1)*((t+cs)*rA-base[0]*rs)
    assert (d*N-(t+cs)*H) % (b*b) == 0

    def check(P):
        trace = -implicit(P)[3]/(3*b[2]**2)
        den = 3*b*b*H
        assert (N*P).degree() <= den.degree()-2
        assert residues(N*P, den, b*b) == trace
        assert -residues(N*P, den, H) == trace
        assert residues((t+cs)*P, 3*b*b*d, b*b) == trace
        return int(trace)

    assert check(x*t**4) == S
    traces = []
    for e in labels:
        P = nmod_poly([], p)
        for (ix, iz, ia, ir, it, last), v in jet(e).items():
            assert not last
            m = (int(v.numerator)*inv(v.denominator)*inv(D)*z**iz*a**ia) % p
            P += m*x**ix*r**ir*t**it
        traces.append(check(P))
    assert len(traces) == 26
    print("Pencil mod", p, "trace for xt^4", S, "labels", len(traces),
          "nonzero", sum(bool(i) for i in traces))


if __name__ == "__main__":
    divergence()
    example()
    diagonal()
    for seed in SEEDS:
        pencil(seed)
    assert 6**7*8 == 64*34992
    assert 34992*(6-1)*(6*3**3-1)*12 == 6*56337120
