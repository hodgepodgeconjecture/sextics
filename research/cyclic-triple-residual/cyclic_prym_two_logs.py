"""Rational identities for cyclic-prym-two-logs.md.

Prepared with OpenAI Codex assistance. No protected solution is assumed.
"""
from itertools import combinations
import sympy as sp


def slope():
    # H-J is S, with H=Theta-z varying in m
    p, L, M, i, j, dp, di, alpha = sp.symbols("p L M i j dp di alpha")
    J = M+p*L+p**2
    N = M-L**2/4
    A = L**2+p*L-2*M
    xi = -4*p**2*N/(2*M+p*L)**2
    assert sp.cancel(xi.diff(p)+16*p*M*N/(2*M+p*L)**3) == 0
    H = M+i*L+i**2
    S = H-J
    a = (alpha-(2*p+L)*dp)/S-2*dp/p
    # Take exterior product in dm, dz+(c+p)dm.
    first = -J*L-4*M*N*dp/p
    second = (J*alpha-H*(2*p+L)*dp)/S
    assert sp.cancel(-(first-A*second)/J-L-L**2*dp/p-A*a) == 0
    # Project to the i sheet, i+j=-L and di is the m derivative of i
    val = (1+L*dp/p+(p-j)*a)/(i-j)
    val = val.subs(alpha, (2*i+L)*di+p-i).subs(L, -i-j)
    assert sp.cancel(val-(dp-di)/(p-i)+dp/p) == 0
    print("Moving correction and projected logarithm")


def log_forms():
    q, L, p, dL, dM, dp = sp.symbols("q L p dL dM dp")
    M = -q*(q+L)
    dq = -(dM+q*dL)/(2*q+L)
    A = (dM+p*dL-(2*M+p*L)*dp/p)/(p**2+p*L+M)
    C = (p+L)*A-dL+L*dp/p
    assert sp.cancel(-(2*q+L)*(dq-q*dp/p)/(p-q)-C-q*A) == 0
    delta = L**2-4*M
    alpha = (4*M*dL-2*L*dM)/(3*M*delta)
    theta = -dM/(3*M)-(2*L*dL-4*dM)/(2*delta)+L*alpha/2
    assert sp.cancel(-2*dq/(3*q)-(2*dq+dL)/(2*q+L)-theta-q*alpha) == 0
    # The two independent normalized directions and the correction
    u, y, z = sp.symbols("u y z")
    f = lambda x: 1+x+u*x**2
    ell = lambda x: sp.Matrix([[x**2, 1+2*u*x, 0], [x*(1+x), u*(2+x), 0]])
    assert sp.expand(ell(y)[:, :2].det()+y*f(y)) == 0
    ny = ell(y)[0, :]/f(y)
    nz = sp.Matrix([[z**2, 0, 1+2*u*z]])/f(z)
    d = sp.Matrix.vstack(ny, nz, sp.Matrix([[0, -2/y, 2/z]])/3).det()
    assert sp.cancel(d-2*(y-z)/(3*f(y)*f(z))) == 0
    # Two directions transverse to the common line
    block = sp.Matrix.hstack(ell(y)[:, 1], ell(z)[:, 1])
    assert sp.expand(block.det()-u*(1-4*u)*(z-y)) == 0
    print("One-form identities and the correction factor")


def chart():
    v, x, b, t = sp.symbols("v x b t")
    k = sp.Rational(5, 7)
    c = v*x*b
    e = v**6+x**6+b**6+k*(x*b+v*b**3)
    L = k*(b+c+t)
    M = e+k*c*t+t**2+t**(-2)
    coords = [M/L**2, L/v**3, L/x**3, L]
    spec = {v: 1, x: 2, b: 1}
    point = {**spec, t: 1}
    J = sp.Matrix(coords).jacobian([v, x, b, t]).subs(point).det()
    assert J == sp.Rational(2115, 784)
    polynomials = []
    for h in (v, x):
        g = sp.cancel(7*t**2*(h**6+h**3*L+M))
        p = g.subs(spec)
        assert sp.degree(p, t) == 4 and p.subs(t, 0) == 7
        for f in (p.diff(t), g.diff(b), L, M, L**2-4*M):
            numerator = sp.cancel(f.subs(spec)).as_numer_denom()[0]
            assert sp.gcd(p, numerator, t) == 1
        polynomials.append(p)
    assert sp.gcd(*polynomials, t) == 1
    print("Coordinate determinant", J, "moving quartics", polynomials)

    # Direct wedge map on pairs of two-forms, evaluated in normalized coordinates
    u, y, z, _ = [f.subs(point) for f in coords]
    cols = []
    e4 = sp.eye(4)
    for i, a in enumerate((y, z), start=1):
        A = a**2*e4[0, :]+(1+2*u*a)*e4[i, :]
        C = a*(1+a)*e4[0, :]+u*(2+a)*e4[i, :]
        for l, n in combinations(range(4), 2):
            cols.append([sp.Matrix.vstack(form, e4[l, :], e4[n, :], e4[j, :]).det()
                         for form in (A, C) for j in range(4)])
    assert sp.Matrix(cols).rank() == 8
    print("Direct rational wedge rank 8")


def example():
    L, M = sp.symbols("L M")
    S = 1+L+M
    delta = L**2-4*M
    f = S*L**2*M
    VL, VM = f.diff(M), -f.diff(L)
    a = sp.cancel((VL+VM)/S)
    assert a == L**2-2*L*M and VL.diff(L)+VM.diff(M) == 0
    j = 3*delta*a/4
    assert sp.cancel(j*4/(3*delta)-a) == 0
    G = sp.cancel((1+L)*a-VL-j.diff(L)+L*j/(3*delta))
    assert sp.expand(G+11*L**3/4-4*L*M+6*M**2) == 0
    print("Example with varying cofactor", a, "gives", G)


if __name__ == "__main__":
    slope()
    log_forms()
    chart()
    example()
