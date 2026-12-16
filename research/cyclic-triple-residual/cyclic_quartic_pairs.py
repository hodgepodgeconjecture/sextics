"""Trace through complementary pairs of roots of the gamma quotient.

All identities are symbolic in characteristic zero. C, L and M are initially
independent. For the connection checks we use the function field chart
s = a - 1/a, z = a + 1/a, q = L/s and M = Cz - q^2 of the pair space.
"""
from itertools import combinations, product

import sympy as sp

from small_denominator_bound import add, polynomial, source, sub, weight


U, W, L, M, C, z, a, h = sp.symbols('U W L M C z a h')
P = U**4 + L*U**3 + M*U**2 + C**2
f = (z**2-4)*(C*z-M)-L**2
K = sp.diff(f, z)
Delta = sp.discriminant(f, z)
s = a-1/a
la = a+1/a
qa = L/s
chart = {M: C*la-qa**2, z: la}


def zero(x):
    if isinstance(x, sp.MatrixBase):
        for t in x:
            zero(t)
    else:
        assert sp.cancel(x) == 0, x


def record_and_graph():
    u, v, t, x, y, w, r = sp.symbols('u v T x y w r')
    variables = u, v, t, x, y, w
    k = sp.Rational(5, 7)
    ell = k*(v*x*y+t**3)
    m = v**6+t**6+x**6+y**6+k*(r**2*x*y+r*(v*y**3+t**3*y)+v*t**3*x*y)
    base = U**2+W**2+L*U+M
    poly = base.subs({U: u**3, W: w**3, L: ell, M: m}).subs(r, u*w)
    assert sp.Poly(7*poly, *variables).as_dict() == polynomial
    assert source == (3, 0, 0, 3, 0, 0)
    zero(P.subs(C, U*W)-U**2*base)
    jump = sp.Matrix([u**3, u*w]).jacobian([u, w])
    zero(jump.det()-3*u**3)
    assert sp.gcd(sp.Poly(Delta.subs({C: 1, L: k}), M),
                  sp.Poly(Delta.subs({C: 1, L: k}), M).diff()).degree() == 0
    assert Delta.subs({C: 1, L: k, M: 1}) != 0
    # Coordinates v,T,x,y,R on the cone. Flat partials in the note
    # use v=1, but the line with T=R=1 is simpler in this chart.
    print('Record, source, Jacobian and four distinct finite branch values verified.')

    moves = {e for e in polynomial if max(e) != 6} | {(3, 3, 0, 0, 0, 0), (4, 0, 0, 1, 0, 1)}
    assert len(moves) == 8 and all(e[0]-e[5] in (0, 3) for e in moves)
    assert all(weight(e) == (0, 0, 0) for e in moves)
    labels = {e for e in product(range(5), repeat=6)
              if sum(e) % 6 == 0 and weight(e) == weight(source)}
    seen, step = set(), {source}
    while step:
        seen |= step
        step = {b for v0 in step for e in moves for b in (add(v0, e), sub(v0, e))
                if b in labels and b not in seen}
    assert seen == labels and len(labels) == 186
    assert (3, 0, 0, 0, 0, 3) in seen
    print('The eight velocities stay inside the quartic presentation and connect all 186 labels.')


def trace():
    assert sp.expand(sp.discriminant(P, U)-C**2*Delta) == 0
    assert sp.degree(Delta, M) == 4
    Q = U**2+a*qa*U+a*C
    Qc = Q.subs(a, 1/a)
    G = M-la*C+qa**2
    zero(P-Q*Qc-U**2*G)
    zero(G+f.subs(z, la)/s**2)
    zero(f.subs(chart))
    zero((a*sp.diff(G, a)).subs(chart)+K.subs(chart)/s)
    # The sum of U/P'(U) at the two roots of Q.
    b = sp.symbols('b')
    d = a*C/b
    zero(-(sp.diff(a*qa, a)+C/b)/(b-d)-(sp.diff(a*qa, a)+C/d)/(d-b)-1/a)
    zero((P.subs({M: -U**2-L*U-W**2, C: U*W})))
    pairs = list(combinations(range(4), 2))
    incidence = sp.Matrix([[int(i in p) for i in range(4)] for p in pairs])
    assert incidence.T*incidence == 2*sp.eye(4)+sp.ones(4)
    assert sp.Matrix.vstack(*(incidence[i, :]+incidence[-i-1, :] for i in range(3))) == sp.ones(3, 4)
    print('Pair factorization, differential trace and reverse factor two verified.')


def connection():
    I = sp.eye(3)
    e0, e1, e2 = I[:, 0], I[:, 1], I[:, 2]
    Z = sp.Matrix([[0, 4, L/C], [1, 0, 0], [0, L, M/C]])
    H = 3*C*Z**2-2*M*Z-4*C*I
    zero(Z.charpoly(z).as_expr()-f/C)
    zero(H.det()+Delta/C)
    E = sp.Matrix([[qa, la*qa, s]])
    zero(E*Z.subs(chart)-la*E)
    # No L denominator is needed in the matrix frame.
    zero(E*H.subs(chart)-K.subs(chart)*E)
    for variable in (L, M, C):
        l, m, c = [int(variable == t) for t in (L, M, C)]
        B = m*I-c*Z
        linear = 2*L*l*I+(Z**2-4*I)*B
        q1 = C*l*e2-Z*B*e0
        s1 = 2*l*Z*e0+Z*B*e2
        numer = sp.Matrix.hstack(q1, Z*q1+linear*e0, s1)
        # Implicit derivation at a moving ordered pair, evaluated on the chart.
        dz = -sp.diff(f, variable)/K
        da = (a*dz.subs(chart)/s)
        change = E.diff(variable)+E.diff(a)*da
        zero(K.subs(chart)*change-E*numer.subs(chart))
        # The protected source is minus differentiation of the traced volume in L,
        # apart from x^3 and the common factor 1/3.
        if variable == L:
            expected = sp.diff(s/K.subs(chart), L)+sp.diff(s/K.subs(chart), a)*da
            zero(K.subs(chart)**3*expected-
                 E.dot((H*s1-2*L*(6*C*Z-2*M*I)*e2).subs(chart)))
        if variable == M:
            expected = sp.diff(s/K.subs(chart), a)*da
            zero(K.subs(chart)**3*expected-
                 E.dot((H*(s1+2*Z*e2)-(6*C*Z-2*M*I)*linear*e2).subs(chart)))
    print('Three differentiation matrices and both source identities verified.')


if __name__ == '__main__':
    record_and_graph()
    trace()
    connection()
