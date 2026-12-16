"""Pair transfer with both cubic coefficients, on the arithmetic parameter plane.

Exact symbolic checks. The proof and the scope of the two sources are in
cyclic-quartic-two-parameter.md. No primitive is assumed or produced.
"""
from itertools import combinations

import sympy as sp

from cyclic_two_parameter_simplicity import MIXED, SECOND, polynomial, source, weight


def zero(expr):
    assert sp.cancel(expr) == 0, expr


def check_plane():
    u, v, T, x, y, w, R, alpha, beta = sp.symbols('u v T x y w R alpha beta')
    axes = (u, v, T, x, y, w)
    U, W = u**3, w**3
    L = alpha*(T**3+v*x*y)
    J = -beta*x**3
    M = (v**6+T**6+x**6+y**6
         + alpha*(R**2*x*y+R*(v*y**3+T**3*y)+v*T**3*x*y)
         + beta*(v**3*T**3+R*v**3*x+v*T**3*x**2-v**2*x**4-R**2*x*y))
    F = (U**2+W**2+L*U+J*W+M).subs(R, u*w)
    assert sp.Poly(F.diff(alpha), *axes).as_dict() == MIXED
    assert sp.Poly(F.diff(beta), *axes).as_dict() == SECOND
    zero(F.subs({alpha: 0, beta: 0})-sum(z**6 for z in axes))
    assert sp.Poly(7*F.subs({alpha: sp.Rational(5, 7), beta: 0}), *axes).as_dict() == polynomial
    other = sp.Poly(U*W, *axes).monoms()[0]
    assert source == (3, 0, 0, 3, 0, 0) and other == (3, 0, 0, 0, 0, 3)
    assert weight(other) == weight(source)
    zero(sp.Matrix([U, u*w]).jacobian([u, w]).det()-3*U)
    print('Both velocities, Fermat, the fixed record, two labels and the Jacobian agree.')


U, L, J, C, M, a, z = sp.symbols('U L J C M a z')
P = U**4+L*U**3+M*U**2+J*C*U+C**2
D = z**2-4
f = D*(C*z-M)-L**2-J**2+z*L*J
H = f.diff(z)
Z, s = a+1/a, a-1/a
B = (a*L-J)/s
Q = U**2+B*U+a*C
Qc = Q.subs(a, 1/a)
G = M-C*Z+(L**2+J**2-Z*L*J)/s**2


def check_incidence():
    zero(P-U**2*(U**2+(C/U)**2+L*U+J*C/U+M))
    zero(P-Q*Qc-U**2*G)
    zero(G*s**2+f.subs(z, Z))
    zero(a*G.diff(a)+H.subs(z, Z)/s+2*Z*G/s)
    for sign in (-1, 1):
        zero(f.subs(z, 2*sign)+(L-sign*J)**2)
    zero(sp.discriminant(P, U)-C**2*sp.discriminant(f, z))
    # A simple-root point at the exact member with v=T=R=1 and x=y=0.
    value = {C: 1, L: sp.Rational(5, 7), J: 0, M: 2}
    assert sp.discriminant(f, z).subs(value) != 0
    print('Factorization, discriminants and invertibility on a fixed-member open set agree.')

    # b,d are the two roots of Q. On G=0 use P'(b)=Q'(b) Qc(b)
    # and (partial_a Q)(b) Qc(b)=-b^2 partial_a G.
    b = sp.Symbol('b')
    d = a*C/b
    zero(-(B.diff(a)+C/b)/(b-d)-(B.diff(a)+C/d)/(d-b)-1/a)
    incidence = sp.Matrix([[int(i in pair) for i in range(4)] for pair in combinations(range(4), 2)])
    assert incidence.T*incidence == 2*sp.eye(4)+sp.ones(4)
    print('Two-root sum and reverse factor two agree.')


def check_residues():
    # dU/(3U) times A/F^2 has numerator A U^3 over 3 P^2.
    # Compare its direct Laurent coefficient with the moving-root rule.
    pu = P.diff(U)
    h = U/pu
    for variable, numerator in ((L, U), (M, sp.S.One)):
        g = numerator*U**3
        residue = (g.diff(U)*pu-g*pu.diff(U))/pu**3
        root_change = -P.diff(variable)/pu
        zero(residue+h.diff(variable)+root_change*h.diff(U))
    print('Both moving-root derivatives match direct Laurent coefficients.')


def check_connection():
    # A chart with L,J,C,a independent. Vary a to follow f=0.
    chart = {z: Z, M: C*Z-(L**2+J**2-Z*L*J)/s**2}
    zero(f.subs(chart))
    for variable in (L, J, M, C):
        dz = -f.diff(variable)/H
        da = (a*dz/s).subs(chart)

        def along(value):
            return value.diff(variable)+value.diff(a)*da

        zero(along(Z)-dz.subs(chart))
        zero(along(chart[M])-int(variable == M))

        def connection(value):
            return value.diff(variable)+(value.diff(z)+z*value/D)*dz

        for A in (sp.S.One, z, z**2):
            zero(along(s*A.subs(chart))-s*connection(A).subs(chart))
        if variable in (L, M):
            if variable == L:
                expected = ((2*L-z*J)*(z*H-D*H.diff(z))-J*D*H)/(D*H**3)
            else:
                expected = (3*z*H-D*H.diff(z))/H**3
            zero(connection(1/H)-expected)
            # Direct differentiation of the pulled-back trace with moving a.
            zero(along(s/H.subs(chart))-s*expected.subs(chart))
    print('Odd connection and both transferred double-pole sources agree.')


if __name__ == '__main__':
    check_plane()
    check_incidence()
    check_residues()
    check_connection()
