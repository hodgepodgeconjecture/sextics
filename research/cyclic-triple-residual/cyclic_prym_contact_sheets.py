"""Closed weights across 72 inverse sheets, using simultaneous Taylor series.

Python 3.10+, python-flint, NumPy, SymPy, PyYAML.
Prepared with OpenAI Codex assistance.
"""

from itertools import product

import numpy as np
import sympy as sp
from flint import nmod_mat, nmod_poly

from cyclic_prym_tritangents import projected
from cyclic_prym_wave_targets import labels


ZERO = (0, 0, 0)


def indices(order):
    return [(i, j, m-i-j) for m in range(order+1)
            for i in range(m+1) for j in range(m-i+1)]


def below(a):
    return product(*(range(i+1) for i in a))


def subtract(a, b):
    return tuple(i-j for i, j in zip(a, b))


def inc(a, j):
    return tuple(v+int(i == j) for i, v in enumerate(a))


def exponents():
    return [(i, j, q) for i in range(3) for j in range(5) for q in range(5)
            if j+q in ((0, 1, 2, 3, 5), (0, 2), (1,))[i]]


def shape(r, c, d, k):
    return k*(r**3+r*d+c*d), r**6+k*((r**3+r**2)*c*d+r*d**3), c**6+d**6


def jac(r, c, d, k):
    return [[k*(3*r*r+d), k*d, k*(r+c)],
            [6*r**5+k*((3*r*r+2*r)*c*d+d**3), k*(r**3+r*r)*d,
             k*((r**3+r*r)*c+3*r*d*d)],
            [0, 6*c**5, 6*d**5]]


def formulas():
    r, c, d, L, g, h = sp.symbols("r c d L g h")
    k = sp.Rational(5, 7)
    ell, m, n = shape(r, c, d, k)
    a = ell/k
    numer = (2*a*r+(2-k)*a*c-(1-k)*c*c*d-(2-k)*r*c*d
             -r*r*d-k*r*r*c-k*r*d*d)
    assert sp.expand(d*numer-a*a+m) == 0
    J = sp.Matrix(jac(r, c, d, k))
    first = J*sp.Matrix([-r/d, 0, 0])
    second = J*sp.Matrix([0, c/d, 1])
    assert all(sp.cancel(i-j) == 0 for i, j in zip(first, (
        -3*ell/d+k*(2*r+3*c), -6*m/d+k*(3*r**3*c+4*r*r*c+5*r*d*d), 0)))
    assert all(sp.cancel(i-j) == 0 for i, j in zip(second, (
        k*(r+2*c), k*(2*r**3*c+2*r*r*c+3*r*d*d), 6*n/d)))

    # Check the actual primitive. g represents f(n), h its derivative.
    coords = [r, c, d]
    one = [sp.S.Zero, r*g, -r*g*c/d]

    def diff(i, j):
        return one[j].diff(coords[i])+h*n.diff(coords[i])*one[j].diff(g)

    for i, expected in enumerate([-r*(g+6*n*h)/d, c*g/d, g]):
        j, l = (i+1) % 3, (i+2) % 3
        assert sp.cancel(diff(j, l)-diff(l, j)-expected) == 0
    assert len(labels) == 26
    E = set(exponents())
    assert len(E) == 20
    assert E == {(i, j, q) for i, _, _, j, q, _ in labels if i < 3}
    for i, _, t, j, q, w in labels:
        assert t+2*((2*i+3*j+3*q+w+3)//6) <= 8
        assert (2*i+3*j+3*q+w+3) % 6 == 0
        if i >= 3:
            pol = (L-r*d-c*d)*r**(i-3)*c**j*d**q
            assert set(sp.Poly(pol, r, c, d).monoms()) <= E
    print("Twenty functions, vector fields and primitive verified")


def sheets(p, ell, m, n):
    k = 5*pow(7, -1, p) % p
    L = ell*pow(k, -1, p) % p
    x, y = sp.symbols("x y")
    U = L-x**3-x*y
    f = x**6+k*((x**3+x*x)*U+x*y**3)-m
    g = U**6+y**12-n*y**6
    sub = sp.subresultants(f, g, y)

    def pol(f):
        return nmod_poly([int(a) % p for a in reversed(sp.Poly(f, x).all_coeffs())], p)

    M = pol(sub[-1])
    assert M.degree() == 72 and M.gcd(M.derivative()) == 1

    def inverse(f):
        g, a, _ = f.xgcd(M)
        assert g == 1
        return a

    a, b = sp.Poly(sub[-2], y).all_coeffs()
    d = -pol(b)*inverse(pol(a)) % M
    r = nmod_poly([0, 1], p)
    c = (L-r**3-r*d)*inverse(d) % M
    assert [f % M for f in shape(r, c, d, k)] == [ell, m, n]
    A = jac(r, c, d, k)
    det = sum(A[0][j]*(A[1][(j+1) % 3]*A[2][(j+2) % 3]
                       - A[1][(j+2) % 3]*A[2][(j+1) % 3]) for j in range(3))
    h = inverse(det)
    B = [[h*(A[(j+1) % 3][(i+1) % 3]*A[(j+2) % 3][(i+2) % 3]
             - A[(j+1) % 3][(i+2) % 3]*A[(j+2) % 3][(i+1) % 3]) % M
          for j in range(3)] for i in range(3)]
    return M, (r, c, d), B, k


class Series:
    def __init__(self, value, modulus):
        self.mod = modulus
        self.a = {ZERO: value}

    def __add__(self, other):
        z = Series(0, self.mod)
        z.a = self.a.copy()
        terms = other.a if isinstance(other, Series) else {ZERO: other}
        for a, b in terms.items():
            z.a[a] = z.a.get(a, 0)+b
        return z

    __radd__ = __add__

    def __mul__(self, other):
        z = Series(0, self.mod)
        if isinstance(other, Series):
            for a, b in self.a.items():
                for i, j in other.a.items():
                    if sum(a)+sum(i) <= 4:
                        t = tuple(v+w for v, w in zip(a, i))
                        z.a[t] = z.a.get(t, 0)+b*j
            z.a = {a: b % self.mod for a, b in z.a.items()}
        else:
            z.a = {a: b*other % self.mod for a, b in self.a.items()}
        return z

    __rmul__ = __mul__

    def __pow__(self, j):
        if j == 0:
            return Series(nmod_poly([1], self.mod.modulus()), self.mod)
        v = self
        for _ in range(j-1):
            v = v*self
        return v

    def __sub__(self, other):
        return self+(-1*other)

    def inv(self):
        g, b, _ = self.a[ZERO].xgcd(self.mod)
        assert g == 1
        y = Series(b, self.mod)
        for a in indices(4)[1:]:
            y.a[a] = -b*sum(self.a[i]*y.a[subtract(a, i)]
                            for i in below(a) if i != ZERO) % self.mod
        return y


def taylor(p, ell, m, n):
    M, points, B, k = sheets(p, ell, m, n)
    r, c, d = [Series(h, M) for h in points]
    for order in range(1, 5):
        F = shape(r, c, d, k)
        for a in (t for t in indices(order) if sum(t) == order):
            v = [int(order == 1 and a[i])-x.a.get(a, nmod_poly([], p))
                 for i, x in enumerate(F)]
            for j, x in enumerate((r, c, d)):
                x.a[a] = sum(B[j][i]*v[i] for i in range(3)) % M
    for i, x in enumerate(shape(r, c, d, k)):
        for a in indices(4):
            assert x.a[a] == ((ell, m, n)[i] if a == ZERO else int(sum(a) == 1 and a[i]))
    A, B, C = jac(r, c, d, k)
    J = A[0]*(B[1]*C[2]-B[2]*C[1])-B[0]*(A[1]*C[2]-A[2]*C[1])
    h = J.inv()
    assert all(v == int(a == ZERO) for a, v in (J*h).a.items())
    H = [r**i*c**j*d**l*h for i, j, l in exponents()]
    mats = {}
    for a in indices(3):
        row = [v for h in H for v in [h.a[a]]+[h.a[inc(a, j)]*(a[j]+1) for j in range(3)]]
        mats[a] = nmod_mat([[g[j] for j in range(72)] for g in row], p).transpose()
    return mats, H, (r, c, d), h


def prolonged(matrices, p):
    # Unknowns are the Taylor coefficients of (div U_h, U_h) through
    # order three. Keep all 72 rows and impose 20 divergence equations
    # through order two. Array axes group the orders, sheets and slots.
    idx = indices(3)
    arrays = {a: np.array(g.tolist(), dtype=np.int64) for a, g in matrices.items()}
    H = arrays[ZERO][:, ::4]
    assert nmod_mat(H.tolist(), p).rank() == 20
    assert matrices[ZERO].rank() == 71
    G = np.zeros((20, 72, 20, 80), dtype=np.int64)
    for i, a in enumerate(idx):
        for b in below(a):
            G[i, :, idx.index(b), :] = arrays[subtract(a, b)]
    E = np.zeros((10, 20, 20, 80), dtype=np.int64)
    for i, a in enumerate(indices(2)):
        E[i, :, i, ::4] = -np.eye(20, dtype=np.int64)
        for j in range(3):
            E[i, :, idx.index(inc(a, j)), j+1::4] = (a[j]+1)*np.eye(20, dtype=np.int64)
    M = np.vstack([G.reshape(-1, 1600), E.reshape(-1, 1600)])
    assert M.shape == (1640, 1600)
    assert nmod_mat(M.tolist(), p).rank() == 1595
    print(f"p={p}, ranks 20, 71, 1595, nullity 5")


def individual(p, H, coordinates, h):
    directions, targets = projected(1)
    # Use the original monomials before taking derivatives.
    r, c, d = coordinates
    order = [(4, 1), (1, 2), (1, 3), (1, 1)]
    extra = []
    for i, _, t, j, q, w in labels:
        term = (r**i*c**j*d**q*h).a
        slot = t, (2*i+3*j+3*q+w+3)//6
        extra.append((order.index(slot), [term[inc(ZERO, z)] for z in range(3)]))
    for direction in directions:
        coefficients = targets*direction.inv()
        values = [u.a[ZERO] for u in H]
        for t, derivatives in extra:
            values.append(sum(int(coefficients[t, i])*g for i, g in enumerate(derivatives)))
        assert nmod_mat([[g[j] for j in range(72)] for g in values], p).rank() == 46
    print("Eight differences, each adds 26 independent derivative terms")


if __name__ == "__main__":
    formulas()
    for seed in [(29, 14, 8, 12), (1009, 12, 17, 11)]:
        p = seed[0]
        mats, H, coordinates, h = taylor(*seed)
        prolonged(mats, p)
        if p == 29:
            individual(p, H, coordinates, h)
