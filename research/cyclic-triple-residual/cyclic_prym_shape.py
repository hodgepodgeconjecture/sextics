"""Closed one-forms on the shape fibers. Prepared with OpenAI Codex assistance."""
from itertools import product

import sympy as sp

r, t, p, s, R, v, a, C, B, n = sp.symbols("r t p s R v a C B n")
D = p**2 - 4*p**3 - 4*n + 18*n*p - 27*n**2
k = sp.Rational(5, 7)
P = (r**6 + k*((r**3+r**2)*t**2*C*B+r*t**3*B**3)
     + a*k**2*(r**3+r*t*B+t**2*C*B)**2)


def box(d):
    return [(i, j) for i in range(d//2+1) for j in range(d//3+1)
            if 2*i+3*j <= d]


def coordinates():
    assert sp.Poly(P, r, t).monoms()[0] == (6, 0)
    assert set(sp.Poly(P, r, t).monoms()) <= set(box(12))
    assert sp.expand(P.subs(t, 0) - (1+a*k**2)*r**6) == 0
    cubic = 1+s+p*s**2+n*s**3
    assert sp.discriminant(cubic, s).expand() == D
    marks = {n: (s+2)/s**3, p: -(2*s+3)/s**2}
    for f in (cubic, cubic.diff(s), D):
        assert sp.cancel(f.subs(marks)) == 0
    assert sp.Matrix([R/v**2, v**-3]).jacobian([R, v]).det() == -3/v**6
    W = sp.Function("W")(R, v)
    F, G = [sp.Function(h)(R, v) for h in ("F", "G")]
    L = -4*W**3-27+18*v**6*W+v**12*W**2-4*v**18
    assert sp.expand(v**36*D.subs({p: W/v**12, n: v**-18})-L) == 0
    H = F*W.diff(v)-G*W.diff(R)
    right = ((-12*W**2+18*v**6+2*v**12*W)*H
             + (108*v**5*W+12*v**11*W**2-72*v**17)*F)
    assert sp.expand(F*L.diff(v)-G*L.diff(R)-right) == 0
    print("Shape polynomial, discriminant, infinity chart and closedness")


def bounds(j):
    # Enumerate pairs (v-degree, R-degree). Drop a top pure r power
    # because it contributes uniquely to the pole part in G.
    F = {(6*j-2-2*i-3*h, i) for i, h in box(6*j-2)}
    G = {(6*j-4-2*i-3*h, i) for i, h in box(6*j-3)}
    assert (-1, 3*j) not in G
    F.discard((0, 3*j-1))
    G.update((l-1, i+1) for l, i in F)
    G = {(l, i) for l, i in G if l >= 0}
    W = {(12-2*i-3*h, i) for i, h in box(12)}
    H = {(l+m-1, i+h) for (l, i), (m, h) in product(F, W) if m}
    H.update((l+m, i+h-1) for (l, i), (m, h) in product(G, W) if h)
    K = {(l-1, i) for l, i in F if l} | {(l, i-1) for l, i in G if i}
    assert all(2*i+l <= 6*j+9 and i < 18 for l, i in H)
    assert all(l != 5 or i <= 5 for l, i in K)
    assert max([i for l, i in F if not l], default=-1) == (-1, 2, 5)[j-1]
    count = len(box(6*j-6))
    assert count == (1, 7, 19)[j-1]
    print("j", j, "top-form bound", count)


def sample(poly):
    # Independent rank test directly in the original affine chart.
    # Work over the rationals, retaining even the highest pure r term.
    d = sp.Poly(D.subs({p: poly, n: t**6}), r, t, domain=sp.QQ)
    assert sp.gcd(d, d.diff(r)).total_degree() == 0
    ranks = []
    for j in (1, 2, 3):
        columns = []
        for x, limit in ((t, 6*j-2), (r, 6*j-3)):
            for i, h in box(limit):
                u = sp.Poly(r**i*t**h, r, t, domain=sp.QQ)
                # Sign changes of individual columns preserve the rank.
                columns.append((6*d*u.diff(x)-j*u*d.diff(x)).as_dict())
        keys = sorted(set().union(*columns))
        M = sp.Matrix([[col.get(key, 0) for col in columns] for key in keys])
        rank = M.to_DM().rank()
        assert rank == len(columns)
        ranks.append(rank)
    print("Full affine ranks", ranks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    coordinates()
    for power in (1, 2, 3):
        bounds(power)
    sample(r**6)
    sample(P.subs({C: 0, B: 1, a: 1}))
    sample(r**6 + sum((1+i+2*h)*r**i*t**h for i, h in box(12) if h))
