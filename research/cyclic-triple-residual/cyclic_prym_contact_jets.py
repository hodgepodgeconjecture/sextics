"""Finite jet tests on a comparison family. Prepared with OpenAI Codex assistance."""

from itertools import combinations_with_replacement
from math import comb
from random import Random

from flint import nmod_mat, nmod_poly
import sympy as sp


def identities():
    u, v, T, x, y, w, k = sp.symbols("u v T x y w k")
    h = (y**5 + u**5 + u**4*v
         + k*(u*w*T**3 + v*x*T**3 + u**3*v*x + u**2*w**2*x + u*v*y**2*w))
    f = (u**2-x**2)**3 + v**6 + T**6 + w**6 + y*h
    for z in (v, T, w):
        source = z*(x*h.diff(u) + u*h.diff(x))
        assert sp.expand(z*(x*f.diff(u) + u*f.diff(x)) - y*source) == 0
        assert (z*x).diff(u) + (z*u).diff(x) == 0
    t, b, c, s = sp.symbols("t b c s")
    for sign in (1, -1):
        chart = {u: 1, x: sign + t**2*c, v: t*s, T: t*b, w: t, y: 0}
        jac = sp.Matrix([chart[i] for i in (w, v, T, x)]).jacobian([t, s, b, c])
        assert jac.det() == t**4
        z = sp.expand(f.subs(chart))
        assert z.coeff(t, 6) == s**6 + b**6 + 1 - 8*sign*c**3
        assert all(z.coeff(t, i) == 0 for i in range(6))
        e = x*h.diff(u) + u*h.diff(x)
        assert e.subs(chart).subs(t, 0) == 5*sign
        a = (u**3*x**3/f.diff(y)).subs(chart)
        assert sp.expand(a.diff(t).subs(t, 0) + (sign+k)*s) == 0


def jets(p, power, sign, par):
    m = 6*power
    q = m-4
    k = 5*pow(7, -1, p) % p
    t = nmod_poly([0, 1], p)
    s, b, c = par
    u, v, T, x, w = t**0, t*s, t*b, sign+t**2*c, t
    g = (1-x**2)**3 + v**6 + T**6 + w**6
    l = 1 + v + k*(w*T**3 + v*x*T**3 + v*x + w**2*x)
    # Solve g + l*y + k*v*w*y^3 + y^6 = 0, with l(0) = 1.
    y = t*0
    inv = l.inverse_series_trunc(m+1)
    for _ in range(power+1):
        y = (-(g + k*v*w*y**3 + y**6)*inv).truncate(m+1)
    assert (g + y*(l+k*v*w*y**2+y**5)).truncate(m+1) == 0
    assert (y**power).truncate(m) == 0
    fy = l + 3*k*v*w*y**2 + 6*y**5
    eh = (x*(5 + 4*v + k*(w*T**3 + 3*v*x + 2*w**2*x + v*y**2*w))
          + k*(v*T**3 + v + w**2))
    change = (power*y**(power-1)*fy.inverse_series_trunc(q)).truncate(q)
    # Evaluation of all degree-power columns, then four normal variations.
    columns = []
    for mon in combinations_with_replacement((u, v, T, x, y, w), power):
        a = u
        for z in mon:
            a = (a*z).truncate(m)
        columns.append(a)
    columns.extend(change*z for z in (v*eh, T*eh, w*eh, x**3))
    return [[int(z[i]) for z in columns] for i in range(m)]


def check(p, power):
    rng = Random(406)
    m = 6*power
    tall, short = [], []
    for sign in (1, -1):
        for _ in range(32):
            group = jets(p, power, sign, [rng.randrange(p) for _ in range(3)])
            tall.extend(row[:-4] for row in group)
            short.extend(group[:m-4])
    size = comb(power+5, 5)
    ranks = [nmod_mat(tall, p).rank()]
    for cut in (4, 1, 0):
        ranks.append(nmod_mat([row[:size + 4-cut] for row in short], p).rank())
    assert ranks == [size-1, size-1, size+2, size+2]
    print(p, power, ranks)


if __name__ == "__main__":
    identities()
    for prime in (1009, 1013):
        for j in (1, 2, 4):
            check(prime, j)
