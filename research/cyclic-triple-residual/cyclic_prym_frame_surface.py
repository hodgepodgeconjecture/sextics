"""A divided surface chart and the elliptic factor at five.

Run with Python 3, SymPy and PyYAML. Prepared with OpenAI Codex assistance.
"""
from pathlib import Path

import sympy as sp
import yaml

from cyclic_prym_frame_five import at


def system():
    xs = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    loc = dict(zip(map(str, xs), xs))
    root = Path(__file__).resolve().parents[2]
    record = yaml.safe_load((root/'data/cyclic-triple-residual/instance.rec').read_text())
    F = sp.sympify(record['F'], locals=loc)
    u, v, T, x, y, w = xs
    L = (u**3 + u*y*w + v*x*y)*sp.Rational(5, 7)
    P = F.subs(T, 0)
    assert sp.expand(F-P-T**6-L*T**3) == 0
    a = sp.symbols("a0:4")
    b = sp.symbols("b0:4")
    t, p, r = sp.symbols("t p r")  # r = e q
    variables = a+b+(p, r)
    spatial = (u, v, x, w)
    sub = {xi: ai+t*bi for xi, ai, bi in zip(spatial, a, b)}
    sub[y] = t
    Z = 1+5*p*t**2+5*r*t**3
    G = P+Z*L+Z**2
    raw = sp.Poly(G.subs(sub), t)
    eq = [raw.nth(i)/(5 if 2 <= i <= 4 else 1) for i in range(7)]
    jac = sp.Matrix(eq).jacobian(variables)
    C = sp.Poly((2*Z+L).subs(sub), t)
    cols = [sp.Poly(G.diff(xi).subs(sub), t) for xi in spatial]
    cols += [5*t*C, 5*t**2*C]
    M = sp.Matrix(6, 6, lambda i, j: cols[j].nth(i)/(5 if 1 <= i <= 4 else 1))
    return variables, eq, jac, M, C.nth(0)


def seed():
    variables, eq, jac, M, C = system()
    mod = 5**5
    vals = [[x, 0] for x in (0, 2, 1, 2, 3, 3, 4, 0, 2, 5)]
    value = at(vals, variables, mod)

    def scalar(f):
        a, b = value(f)
        assert b == 0
        return a

    J0 = jac[:, :7].applyfunc(lambda f: scalar(f) % 5)
    N0 = M.applyfunc(lambda f: scalar(f) % 5).det() % 5
    assert J0.det() % 5 == 2 and N0 == 4
    assert 81*N0*vals[5][0]*vals[6][0] % 5 == 3
    assert all(scalar(f) % 5 == 0 for f in eq)
    T0 = (-J0.inv_mod(5)*jac[:, 7:9].applyfunc(lambda f: scalar(f) % 5))
    db = T0.col_join(sp.eye(2))[4:8, :]
    ab = sp.Matrix(4, 2, lambda i, j: vals[4*j+i][0])
    Db = -ab.row_join(db).det() % 5
    assert Db == 1 and (N0-2*J0.det()*Db) % 5 == 0
    print('special point, J = 2, N = 4, volume numerator 3, line determinant 1')

    # Lift with b_w=0, p=2, r=5, thus q=e. The free variables stay fixed.
    inv = J0.inv_mod(5)
    for k in range(1, 5):
        residual = [scalar(f) for f in eq]
        assert all(a % 5**k == 0 for a in residual)
        step = -inv*sp.Matrix([a//5**k for a in residual])
        for i in range(7):
            vals[i][0] += (int(step[i]) % 5)*5**k
    assert all(scalar(f) == 0 for f in eq)
    N = M.applyfunc(scalar).det() % mod
    mat = jac.applyfunc(scalar)
    J = mat[:, :7].det()
    assert (mat[1:, 4:].det() - 5*N) % mod == 0

    # Directly differentiate the four a entries in the three free directions.
    # Using r in place of q removes one factor e from the volume.
    tangents = -mat[:, :7].adjugate()*mat[:, 7:]*pow(int(J), -1, mod)
    D = sp.Matrix([pair[0] for pair in vals[:4]]).row_join(tangents[:4, :]).det()
    assert (D*J + 3*scalar(C)*5*N) % mod == 0
    assert D % 25 != 0
    print('lift and endpoint determinant checked modulo', mod)


def frame():
    A, B, R, e, U, V = sp.symbols("A B rho e U V")
    p, q = 3*R**2*A*B, R**3*(B**3-A**3)
    M = sp.Matrix([[A, e*R*B**2], [B, -e*R*A**2]])
    S, T = M*sp.Matrix([U, V])

    def zero(f):
        num, den = sp.cancel(f).as_numer_denom()

        def rem(poly):
            return sp.rem(poly, 9*(A**3+B**3)-1, A)

        assert rem(den) != 0 and rem(num) == 0

    zero(M.det()+e*R/9)
    zero(9*(S**3+T**3)-U**3-e**2*p*U*V**2-e**3*q*V**3)

    def D(f):
        # Differentiate in A holding p fixed.
        dB = -A**2/B**2
        dR = -R*(1/A+dB/B)/2
        return f.diff(A)+dB*f.diff(B)+dR*f.diff(R)

    zero(D(p))
    zero(A*B*D(q)/R**3+1/(54*B**2))
    av, ax, bv, bx = sp.symbols("av ax bv bx")
    H = sp.Matrix([[av, bv], [ax, bx]])*M.inv()
    middle = H[0, 0]*H[1, 1]+H[1, 0]*H[0, 1]
    bracket = bv*bx-3*e*q*(av*bx+bv*ax)/(2*p)-e**2*p*av*ax/3
    zero(27*e**2*middle*D(q)*B**2/R-81*bracket)
    print('frame, elliptic differential and quadratic factor checked')


def moments():
    # x=9A^3 and z=(1-2x)/(9 xi^3) with xi^6=x(1-x)/3.
    x, z, n = sp.symbols("x z n")
    zz = ((1-2*x)/9)**2/(x*(1-x)/3)
    assert sp.cancel(27*zz+4-1/(x*(1-x))) == 0
    log_eta = -sp.Rational(2, 3)*sp.diff(x*(1-x), x)/(x*(1-x))
    log_dz = sp.diff(zz, x, 2)/sp.diff(zz, x)-sp.diff(zz, x)/(2*zz)
    assert sp.cancel(log_eta-log_dz+sp.Rational(5, 6)*sp.diff(27*zz+4, x)/(27*zz+4)) == 0
    assert sp.expand((n-1)*(27*z*z+4)+9*z*z-(9*(3*n-2)*z*z+4*(n-1))) == 0
    print('normalized equation and moment recurrence checked')


if __name__ == '__main__':
    seed()
    frame()
    moments()
