"""Exact checks for cyclic-prym-strict.md. Requires SymPy and PyYAML."""

from pathlib import Path

import sympy as sy
import yaml


u, v, T, x, y, w = Z = sy.symbols("u v T x y w")
spatial = (u, v, x, y, w)


def zero(value):
    assert sy.cancel(value) == 0, value


def direction(field, form):
    return sum(r*form.diff(z) for r, z in zip(field, Z))


def divergence(field):
    return sum(r.diff(z) for r, z in zip(field, Z))


def fermat():
    D, R = u**6+v**6+T**6, x**6+y**6+w**6
    F = D+R
    for q in (1, 2, 3):
        A = u**3*x**(6*q-3)
        initial = [z*A/(6*q*D) if z in Z[:3] else 0*z for z in Z]
        zero(q*direction(initial, F)-A)
        zero(divergence(initial))
        inverse = -sum(F**i/R**(i+1) for i in range(q))
        zero(D*inverse-1+(F/R)**q)
        field = [sy.cancel(D*r*inverse + z*A*F**(q-1)/(6*q*R**q))
                 for r, z in zip(initial, Z)]
        for r in field:
            n, d = r.as_numer_denom()
            assert not d.has(T) and sy.degree(n, T) < 6*q
        zero(q*direction(field, F)-A)
        zero(divergence(field))
        if q == 1:
            for r, z in zip(field, Z):
                zero(r-(z*A/(6*R) if z in Z[3:] else 0))
    print("Fermat strict fields before and after projection at q = 1, 2, 3")


def fixed():
    file = Path(__file__).resolve().parents[2]/"data/cyclic-triple-residual/instance.rec"
    rec = yaml.safe_load(file.read_text())
    assert rec["q"] == 1
    names = "X0 X1 X2 Y0 Y1 Y2".split()
    F, A = (sy.sympify(rec[key], locals=dict(zip(names, Z))) for key in ("F", "A"))
    k = sy.Rational(5, 7)
    L = k*(u**3+u*y*w+v*x*y)
    M = sum(z**6 for z in spatial) + k*(u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w)
    zero(F-T**6-L*T**3-M)
    zero(A-u**3*x**3)
    a, b, c, d = ratios = (u**3/v**3, u*y*w/v**3, x*y/v**2, y**2/v**2)
    zero(d-y**6*(u*y*w*T**3)**2/(T**6*(u*v*y**3*w)**2))
    zero(b-u*v*y**3*w/(v**6*d))
    zero(T**3/v**3-u*y*w*T**3/(v**6*b))
    zero(L/v**3-k*(a+b+c))
    zero(M/v**6-1-a**2-d**3-(c**6+b**6/a**2)/d**3-k*(a*c+b**2*c/d+b*d))
    zero(A/v**6*u*v*x*y*w-v**5*a*b*c**4/d**2)
    J = sy.Matrix([[sy.cancel(z*f.diff(z)/f) for z in spatial] for f in (v, *ratios)])
    assert abs(J.det()) == 6
    E = sy.Matrix([powers for powers, _ in sy.Poly(F, *Z).terms()])
    assert E.rows == 12
    for row in E.tolist():
        assert sum(row) == 6 and row[2] % 3 == 0
        assert (2*row[0]+3*row[3]+3*row[4]+row[5]) % 6 == 0
    from sympy.matrices.normalforms import smith_normal_form

    smith = smith_normal_form(E, domain=sy.ZZ)
    assert [abs(smith[i, i]) for i in range(6)] == [1, 1, 1, 3, 6, 6]
    print("Record, term lattice index 108, quotient functions and volume")


def spatial_equations():
    L, M, A, PL, PM, WL, WM, divP, divW = sy.symbols("L M A PL PM WL WM divP divW")
    # Independent directional derivatives and divergences, before imposing (3).
    F_image = PM+(L/6+T**3)*WM+T**3*(PL+(L/6+T**3)*WL)
    F_image -= T*WL/6*(6*T**5+3*L*T**2)
    div = divP+WL/6+(L/6+T**3)*divW-WL/6
    first = PM-L*PL/6+L**2*WL/18-A
    second = PL+WM-L*WL/3
    zero(F_image-A-first-(T**3+L/6)*second)
    zero(div-divP-(L/6+T**3)*divW)
    Z1M = PM+L*WM/6
    Z2B = PM-L*WM/3-L*(PL-L*WL/3)/2
    zero(Z1M-A-first-L*second/6)
    zero(Z2B-A-first+L*second/3)
    print("Spatial identities with all directional derivatives free")


def coupled():
    l, m, h = sy.symbols("l m h")
    p = m-l**2/4
    t = l**2/(4*m)
    C = sy.Matrix([[-1, 1], [2, -2]])
    D = sy.Matrix([[0, -1], [0, -3]])
    assert (C.eigenvals(), D.eigenvals()) == ({0: 1, -3: 1},)*2
    assert (-(C+D)).eigenvals() == {1: 1, 5: 1}

    def gamma(z):
        return (-5*sy.eye(2)*m.diff(z)/m+C*t.diff(z)/t-D*t.diff(z)/(1-t))/6

    source = -sy.Matrix([4/m+1/p, 2/m+3/p])/6
    ml, ll, dl = (sy.Matrix(sy.symbols(name+"0:2")) for name in ("M", "L", "D"))
    j1 = (1-ml[0])/(6*m)
    j2 = (1-ml[1]+l*ll[1]/2)/(6*p)
    coupling = (ll[0]-ll[1])/(3*l)+j1-j2
    direct = dl+sy.Matrix([5*j1-coupling, 5*j2+2*coupling])
    for value in direct-(dl+gamma(m)*ml+gamma(l)*ll-source):
        zero(value)

    rho = h**3
    w0 = 1/(3*h**2*(2*rho+l))
    row = w0*sy.Matrix([[1+2*rho/l, -2*rho/l]])
    for z, dh in ((m, -w0), (l, -rho*w0)):
        for value in row.diff(z)+dh*row.diff(h)-row*gamma(z):
            zero(value.subs(m, -rho**2-l*rho))
    zero(((row*source)[0]+w0*w0.diff(h)).subs(m, -rho**2-l*rho))
    print("Coupling, residue exponents and both integrating-row equations")


if __name__ == "__main__":
    fermat()
    fixed()
    spatial_equations()
    coupled()
