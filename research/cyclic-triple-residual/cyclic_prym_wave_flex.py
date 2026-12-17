"""Weighted lines at slope zero and an elliptic leading coefficient.

Run with Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_lines import check

EVEN = [
    (17, 1, 6, 0, 11, [6, 0, 9], [13, 0, 7], 14, 3, 7, 4),
    (19, 1, 3, 0, 4, [0, 0, 15], [15, 0, 14], 9, 10, 15, 15),
]

# prime, c, u, z, a, R, Q
TRIPLE = [
    (101, 2, 90, 60, 54, 54, 70),
    (101, 58, 64, 64, 42, 76, 0),
    (1009, 2, 97, 796, 539, 250, 764),
    (1009, 707, 6, 868, 257, 636, 0),
]


def symbolic():
    c, u, z, a, B, C = sp.symbols("c u z a B C")
    k = sp.Rational(5, 7)
    w = z*z-4
    A = a*k**2*w/(w-4*k**2*a)
    b = 2*a*k**2*(w+2*k)/(w-4*k**2*a)
    j = k**2*(1+a*(w+4*k))/(w-4*k**2*a)
    x = -k/b
    pair = [j*x*x*z**sp.Rational(4, 3)/(k*x+A)**2, (1+x**6)*z*z/(k*x+A)**3]
    rank_test = sp.Matrix(pair).jacobian([z, a]).subs({z: 1, a: 3})
    assert sp.cancel(rank_test.det()) != 0

    W = 2*k*(k+B)/(2*C-B)
    aa = B*W/(2*k*k*(W+2*k+2*B))
    assert sp.cancel(b.subs({a: aa, z: sp.sqrt(W+4)})-B) == 0
    assert sp.cancel(j.subs({a: aa, z: sp.sqrt(W+4)})-C) == 0
    j0 = sp.Matrix([W, aa]).jacobian([B, C]).det()/2
    assert sp.cancel(j0-k*(2*C+k)/((B-2*C)**2*(B-2*C-k)**2)) == 0
    at = {B: -k/c, C: -3*u**2/c**2}
    W, aa, j0 = [sp.factor(f.subs(at)) for f in (W, aa, j0)]
    D = sp.factor(W-4*aa*k*k)
    m = k*c+aa*k*k*W/D
    L, M = 42*u*u-5*c, 42*u*u-5*c*c
    N = M+9*c
    r = sp.factor(k*(1+2*k*aa)*j0/(D*c*c))
    ratio = sp.factor(r**6/(aa**4*(1+4*aa)**5*D**3))
    assert sp.cancel(ratio+sp.Rational(7**11, 500000)*c*c*M**3/(L**3*N**5)) == 0
    assert sp.cancel(aa-7*c/(2*(M-5*c))) == 0
    assert sp.cancel(m-5*(84*c*u*u-10*c**3+5*c-5)/(14*M)) == 0

    # Separate every finite support used in the order calculation.
    curve = 2*u**3-1-c**6
    P = sp.factor((W+4)*(-3*u/m)**3)
    tests = [
        (c, 3), (u, 6), (c**6-1, 18), (L, 12), (M, 12), (N, 12),
        (M-5*c, 12), (sp.fraction(sp.factor(W+4))[0], 12),
        (sp.fraction(sp.factor(m))[0], 15),
        (sp.fraction(sp.factor(1-P))[0], 66),
        (sp.fraction(sp.factor(1-4*P))[0], 66),
    ]
    product = sp.Poly(1, c)
    for f, degree in tests:
        res = sp.Poly(sp.resultant(f, curve, u), c)
        assert res.degree() == degree and product.gcd(res).degree() == 0
        if f != c and f != c**6-1:
            assert res.is_sqf
        product *= res
    print("Base Jacobian, differential identity and disjoint finite supports OK")


def jet(seed):
    P, c, u, z, a, R, Q = seed

    def inv(x):
        return pow(int(x), -1, P)

    k = 5*inv(7) % P
    w = z*z-4
    D = (w-4*a*k*k) % P
    m = (k*c+a*k*k*w*inv(D)) % P
    v = z*R**3 % P
    X = (6*c**5-6*u**3*inv(c)) % P
    H = u*(2*v-1)*inv(v*v) % P
    assert (1+c**6-2*u**3) % P == (3*u+m*R*R) % P == 0
    assert (Q**3+v-1) % P == (k*D+2*a*k*k*(w+2*k)*c) % P == 0
    assert (3*u*u*D+c*c*k*k*(1+a*(w+4*k))) % P == 0
    assert H*X % P
    t = nmod_poly([0, 1], P)
    # The fixed u here is its initial value. Use h = b0 + u b2.
    base = [0, -u*R, 0, R, z, a, c, Q, 0, 0]
    unknown = [0, 1, 2, 3, 4, 5, 7 if Q else 6]
    free = [8, 6 if Q else 7, 9]

    def equation(args):
        s, r0, r1, R2, z0, a0, c0, q2, h, b1 = [i % P for i in args]
        x = s*t+c0
        r = R2*t*t+r1*t+r0
        b = q2*(t*t-u)+b1*t+h
        w0 = z0*z0-4
        d = (w0-4*a0*k*k) % P
        poly = (d*(t**6+x**6+1-z0*r**3+k*x*r*r+k*t*r-b**3)
                + a0*k*k*(w0*r+2*(w0+2*k)*x*t)*r
                + k*k*(1+a0*(w0+4*k))*x*x*t*t)
        return [int(poly[i]) for i in range(7)]

    assert not any(equation(base))
    # Interpolate arcs of degree at most three. The cleared equations
    # have total degree at most eight in these ten parameters.
    def coeff(arc, d):
        n = 8*(len(arc)-1)+1
        V = nmod_mat([[pow(i, j, P) for j in range(n)] for i in range(n)], P)
        values = [equation([sum(a*i**j for j, a in enumerate(col))
                            for col in zip(*arc)]) for i in range(n)]
        A = V.inv()*nmod_mat(values, P)
        return [int(A[d, j]) for j in range(7)]

    jac = [coeff([base, [int(i == j) for i in range(10)]], 1) for j in range(10)]
    J = nmod_mat([jac[i] for i in unknown], P)
    assert J.det()
    Ji = J.inv()
    if Q:
        change = -nmod_mat([jac[i] for i in free], P)*Ji
        smaller = nmod_mat([[change[i, j] for j in (3, 4, 5)] for i in range(3)], P)
        B, C = -k*inv(c) % P, -3*u*u*inv(c*c) % P
        j0 = k*(2*C+k)*inv((B-2*C)**2*(B-2*C-k)**2) % P
        assert int(smaller.det()) == 3*Q**4*j0*X*inv(z*z*R**3*c**3*u) % P

    for h, b1 in ((1, 0), (0, 1), (1, 1), (2, 1)):
        arc = [base]
        for order in (1, 2, 3):
            step = [0]*10
            if order == 1:
                step[8], step[9] = h, b1
            arc.append(step)
            delta = -nmod_mat([coeff(arc, order)], P)*Ji
            for j, i in enumerate(unknown):
                step[i] = int(delta[0, j])
            assert not any(coeff(arc, order))
        assert arc[1][0] == arc[2][0] == 0
        assert (X*arc[3][0]-b1*(3*h*h+H*b1*b1)) % P == 0
    print(f"p={P} Q={Q} det={int(J.det())} cubic checked H={H}")


if __name__ == "__main__":
    for row in EVEN:
        check(row)
    symbolic()
    for row in TRIPLE:
        jet(row)
