"""The log fields on one level and their elliptic integral.

Run with Python 3.10+, python-flint, NumPy, SymPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

import sympy as sp
from flint import nmod_mat

from cyclic_prym_wave_jacobian import (
    exps, inv, jet, labels, matrix, mons, prime, weights, x, t, y, R,
)
from cyclic_prym_wave_lines import SEEDS
from cyclic_prym_wave_log_lift import pencil


def single(z, c, dc):
    # R here is U = R_old + h*x*t.
    k = 5*inv(7) % prime
    w = z*z-4
    h = (1+2*k*inv(w)) % prime
    J = R-h*x*t
    Jz = 4*k*z*inv(w*w)*x*t
    L = y*R
    H = (x**6+t**6+y**6-z*J**3+k*x*y*J**2+k*t*J*y**3
         + k*k*inv(w)*x*x*t*t*y*y+c*L**2)
    Hz = (-J**3+(-3*z*J**2+2*k*x*y*J+k*t*y**3)*Jz
          - 2*k*k*z*inv(w*w)*x*x*t*t*y*y+dc*L**2)
    sizes = [6, 6, 6, 7, 5, 2, 5]
    deriv = [H.derivative(i) for i in range(4)]+[Hz, 0*x, 0*x]
    small = [0*x, 0*x, R, y, 0*x, -H, -L]
    rows = []
    for n, f, g in zip(sizes, deriv, small):
        rows.extend((u*f, u*g) for u in mons(n))
    M1 = matrix([f for f, g in rows], 11)
    M2 = matrix([g for f, g in rows], 8)
    M = nmod_mat([a+b for a, b in zip(M1.tolist(), M2.tolist())], prime)
    assert (M.nrows(), M.ncols()) == (295, 298)
    assert M.rank() == 282

    def row(a):
        return sum([matrix([u], n).entries() for u, n in zip(a, sizes)], [])

    generators = []
    for i in [0, 1]:
        for j, mul in [(2, y), (3, R), (4, 1)]:
            a = [0*x]*7
            a[j] = mul*deriv[i]
            a[i] = -mul*deriv[j]
            a[6] = deriv[i] if j < 4 else 0*x
            generators.append(row(a))
    for m in mons(1):
        generators.append(row([-m*deriv[1], m*deriv[0]]+[0*x]*5))
    euler = [x, t, y, 2*R, 0*x]
    for i in [2, 3]:
        for m in mons(weights[i]-1):
            a = [-inv(6)*m*deriv[i]*e for e in euler]
            a[i] += H*m
            a.extend([m*small[i], -inv(2)*m*deriv[i]])
            generators.append(row(a))
    N = nmod_mat(generators, prime)
    assert N.rank() == N.nrows() == 13 and not N*M
    print("One level z,c,c_z", z, c, dc, "matrix and generators", 282, 13)


def symbolic():
    d, A, a, s = sp.symbols("d A alpha s")
    k = sp.Rational(5, 7)
    Q = d*(A-a*d*(2-d))
    f1 = (d+2)/(1-d)**2
    f0 = f1-1/d
    C = 3*Q/(a*d*(d-1))
    D = sp.cancel(C.diff(d)-C*Q.diff(d)/(3*Q))
    assert sp.cancel(f1-A/a*f0-D) == 0
    p0, p1 = sp.symbols("p0 p1")
    assert sp.cancel(f0*p0+a*f1*p1-a/(A-a)*(
        (p0+A*p1)/d-(p0+a*p1)*D)) == 0
    assert sp.cancel((f0-a*f1/a)+1/d) == 0
    r1, r2 = 1+s, 1-s
    b = r1*r2
    X = r2*(d-r1)/((r2-r1)*d)
    delta3 = b/(a*(r2-r1)**2)
    assert sp.cancel(X*(X-1)-delta3*Q.subs(A, a*b)/d**3) == 0
    assert sp.cancel(X.diff(d)-b/((r2-r1)*d**2)) == 0
    norm6 = (a**2*(r2-r1)/(A*(A-a)))**6*delta3**2
    norm6 = sp.cancel(norm6).subs(s**2, 1-A/a)
    assert sp.cancel(norm6-4*a**2*A**(-4)*(1-A/a)**(-5)) == 0
    w = sp.Symbol("w")
    av = A*w/(k*k*(w+4*A))
    th6 = av**4*(1+4*av)**5*(w-4*k*k*av)**3
    at = 1+k*k/w
    alpha = -k*k/(4*at)
    rho6 = 4*alpha**2*k**4*w**3
    norm = 4*alpha**2*A**(-4)*(1-A/alpha)**(-5)
    assert sp.factor(norm)*sp.factor(th6/av.diff(A)**6/rho6) == 1
    lmb = 2*alpha/k
    assert sp.cancel(k*lmb*d+at*lmb**2*d**2-alpha*d*(2-d)) == 0
    assert sp.cancel(lmb**2/rho6-1/(k**6*w**3)) == 0
    print("Elliptic map, normalization, exact correction and level change OK")


def targets():
    # Work in the y=1 chart. The variables x0 and t0 are spatial.
    A, z, x0, t0, R0 = sp.symbols("A z x t R")
    k = sp.Rational(5, 7)
    w = z*z-4
    a = A*w/(k*k*(w+4*A))
    alpha = -k*k*w/(4*(w+k*k))
    L = R0+(1+2*k/w)*x0*t0
    D = sp.factor(w-4*a*k*k)
    vals = {}
    for e in labels:
        g = sp.cancel(sum(
            sp.Rational(int(v.numerator), int(v.denominator))*x0**i*z**j
            * a**h*R0**r*t0**l/D
            for (i, j, h, r, l, _), v in jet(e).items()))
        assert sp.cancel(g.diff(A, 2)) == 0
        vals[e] = g

    def shift(e, b):
        return tuple(i+j for i, j in zip(e, b))

    for e, m in [((1, 0, 0, 0, 0, 1), R0),
                 ((0, 1, 0, 1, 0, 0), x0*t0),
                 ((0, 1, 0, 0, 1, 0), t0)]:
        g = 2*vals[shift(e, (0, 0, 4, 0, 0, 0))]
        for f in [(3, 0, 1, 0, 0, 0), (1, 0, 1, 0, 1, 1),
                  (0, 1, 1, 1, 1, 0)]:
            g += k*vals[shift(e, f)]
        assert sp.cancel(g-k*m*L*(1-A/alpha)) == 0
    assert len(vals) == 26 and len(exps(5)) == 34
    print("All 26 affine coefficients and three single-pole identities OK")


if __name__ == "__main__":
    for point in [8, 3]:
        K = 5*inv(7) % prime
        W = point**2-4
        anchor = -K*K*W*inv(4*(W+K*K)) % prime
        velocity = -K**4*point*inv(2*(W+K*K)**2) % prime
        for level, tangent in [(1, 0), (0, 0), (anchor, velocity), (9, 15)]:
            single(point, level, tangent)
    symbolic()
    targets()
    for seed in SEEDS:
        pencil(seed)
