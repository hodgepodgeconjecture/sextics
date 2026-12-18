"""Replay the two line traces and the interpolation counts over Q(zeta_12).

Run without -O. This checks algebra, not the formal gluing or algebraization.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations_with_replacement
from pathlib import Path

import sympy as sp
import yaml


root = Path(__file__).resolve().parents[2]
data = yaml.safe_load((root / "data/cyclic-triple-residual/instance.rec").read_text())
u, v, T, x, y, w, r = sp.symbols("u v T x y w r")
symbols = dict(zip("X0 X1 X2 Y0 Y1 Y2".split(), (u, v, T, x, y, w)))
F = sp.sympify(data["F"], locals=symbols)
A = sp.sympify(data["A"], locals=symbols)
base = {y: 0, T: 0}
spatial = [u, v, x, w]
assert A == u**3*x**3
assert F.subs(base) == sum(a**6 for a in spatial)
assert F.diff(T).subs(base) == 0
Fy = F.diff(y).subs(base)
assert Fy == sp.Rational(5, 7)*u**3*v*x + sp.Rational(5, 7)*u**2*w**2*x

phi = r**4 - r**2 + 1
assert sp.cyclotomic_poly(12, r) == phi


def reduce_r(f):
    return sp.rem(sp.expand(f), phi, r)


def coeff(f):
    return sp.expand(f).coeff(u, 4).coeff(x, 4)


def trace(P, Q):
    total = 0
    for s in (r, r**3):
        line = {v: r*u, w: s*x}
        # Normal lifts on v- and w-partial charts. Invert both constants.
        num = (P*Q).subs(line)
        total += r*s*coeff(num)/36
    return reduce_r(total)


for sigma in [r, r**3]:
    sub = {**base, v: r*u, w: sigma*x}
    assert reduce_r(F.subs(sub)) == 0
    assert reduce_r(r*sigma*(F.diff(v)*F.diff(w)).subs(sub)/36) == u**5*x**5
    assert reduce_r(A.subs(sub)) == u**3*x**3

linear = v - r*u
quad = (w - r*x)*(w - r**3*x)
qs = [linear*z for z in spatial] + [u**2 + r**5*w**2, quad, u*x]
pairs = [a*b for a, b in combinations_with_replacement(spatial, 2)]
assert len(pairs) == 10


def coordinates(f):
    f = sp.Poly(f, *spatial)
    return [f.coeff_monomial(z) for z in pairs]


B = sp.Matrix([coordinates(f) for f in qs])
P = sp.Matrix([[trace(Fy*z, m) for m in pairs] for z in spatial])
L = sp.Matrix([[trace(A, m) for m in pairs]])
assert (P*B.T).applyfunc(reduce_r).is_zero_matrix
answers = (L*B.T).applyfunc(reduce_r)
assert list(answers) == [0]*6 + [(2*r**2-1)/36]
assert reduce_r((36*answers[-1])**2) == -3


def rank(M):
    # Four rational rows and columns per scalar, using the regular representation.
    cols = []
    for j in range(M.cols):
        for k in range(4):
            col = []
            for a in M[:, j]:
                b = reduce_r(a*r**k)
                col.extend(b.coeff(r, i) for i in range(4))
            cols.append(col)
    qrank = sp.Matrix(cols).rank()
    assert qrank % 4 == 0
    return qrank // 4


assert (rank(B), rank(P), rank(P.col_join(L))) == (7, 3, 4)
print("quadrics 7, obstruction 3, with source 4, 36 times trace", 36*answers[-1])

# H^2 = 6, H.R = 2, R^2 = -6. C = 6H - R.
d = 6*6 - 2
square = 36*6 - 12*2 - 6
g = 1 + (square+2*d)//2
assert (d, square, g) == (34, 186, 128)
cubics = len(list(combinations_with_replacement(spatial, 3)))
rank_on_zeros = cubics - len(spatial)
assert 2*d - (d+2) >= rank_on_zeros == 16
assert (2*g-2) % d != 0
print("degree", d, "genus", g, "zeros", 2*d, "cubic rank", rank_on_zeros)
