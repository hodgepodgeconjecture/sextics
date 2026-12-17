"""Toric boundary and differentials for the quartic pair space.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd

import sympy as sp


T, x, y, R, z, s, q, aux = sp.symbols("T x y R z s q aux")
VARS = T, x, y, R, z, s, q
k = sp.Rational(5, 7)
TERMS = (
    (4, s**2, -z**2),
    (s*q, -k*T**3, -k*x*y),
    (1, T**6, x**6, y**6, -z*R**3, q**2,
     k*R**2*x*y, k*R*y**3, k*R*y*T**3, k*T**3*x*y),
)
POINTS = tuple(tuple(sp.Poly(t, *VARS).monoms()[0] for t in row)
               for row in TERMS)
ROWS = tuple(tuple(m + tuple(-int(i == j) for j in range(3)) for m in row)
             for i, row in enumerate(POINTS))


def dot(xv, yv):
    return sum(a*b for a, b in zip(xv, yv))


def primitive(vec):
    g = gcd(*vec)
    assert g
    return tuple(v//g for v in vec)


def rays(rows):
    """Intersect homogeneous half-spaces using adjacent pairs of rays."""
    n = len(rows[0])
    basis = sp.Matrix(rows).T.rref()[1]
    assert len(basis) == n
    a = sp.Matrix([rows[i] for i in basis])
    b = a.inv()*abs(a.det())
    fan = {primitive([int(v) for v in b[:, i]]):
           sum(1 << j for j in basis if j != basis[i]) for i in range(n)}
    for j, row in enumerate(rows):
        if j in basis:
            continue
        new, plus, minus = {}, [], []
        for v, sv in fan.items():
            d = dot(row, v)
            if d > 0:
                plus.append((v, sv, d))
            if d < 0:
                minus.append((v, sv, d))
            if d >= 0:
                new[v] = sv if d else sv | (1 << j)
        for v, sv, d in plus:
            for w, sw, e in minus:
                common = sv & sw
                if common.bit_count() < n-2:
                    continue
                if any((mask & common) == common and mask not in (sv, sw)
                       for mask in fan.values()):
                    continue
                h = primitive([d*t-e*r for r, t in zip(v, w)])
                new[h] = common | (1 << j)
        fan = new
    assert len(fan) == len(set(fan.values()))
    for v, mask in fan.items():
        assert all(dot(v, row) >= 0 for row in rows)
        assert mask == sum(1 << i for i, row in enumerate(rows) if not dot(v, row))
    return list(fan)


def facets_and_faces():
    """Use the cone of common lower bounds for the three polytopes."""
    normals = rays(sum(ROWS, ()))
    facets = {}
    allfaces = {tuple(tuple(range(len(row))) for row in ROWS)}
    for w in normals:
        face = tuple(tuple(j for j, m in enumerate(row) if not dot(m, w))
                     for row in ROWS)
        if not all(face):
            continue
        assert gcd(*w[:7]) == 1
        facets[w[:7]] = sum(w[7:])
        cuts = {tuple(tuple(sorted(set(u) & set(v))) for u, v in zip(f, face))
                for f in allfaces}
        allfaces.update(c for c in cuts if all(c))
    active = [f for f in allfaces if min(map(len, f)) >= 2]
    print("Cone rays, facets, nonempty faces, active faces",
          len(normals), len(facets), len(allfaces), len(active))
    assert (len(normals), len(facets), len(allfaces), len(active)) == (35, 33, 2579, 378)
    return facets, active


def candidates(active):
    """A gradient dependence forces a kernel vector with no entry zero."""
    parts = {tuple((i, f[i]) for i in ii) for f in active for r in (1, 2, 3)
             for ii in combinations(range(3), r)}
    cases = []
    for part in sorted(parts):
        a = sp.Matrix([ROWS[i][j] for i, indices in part for j in indices]).T
        ker = a.nullspace()
        if all(any(v[j] for v in ker) for j in range(a.cols)):
            cases.append(part)
    assert len(cases) == 20
    return cases


def full_triangle(part):
    """Recognize pair systems of coordinate sections, with u and w kept."""
    assert part[0] == (0, (0, 1, 2)) and len(part) == 3
    chosen = set(part[2][1])
    v0, t0, x0, y0 = (j in chosen for j in range(4))
    assert set(part[1][1]) == {0} | ({1} if t0 else set()) | (
        {2} if v0 and x0 and y0 else set())
    assert chosen == {j for j, keep in enumerate(
        (v0, t0, x0, y0, True, True, x0 and y0, v0 and y0,
         y0 and t0, v0 and t0 and x0 and y0)) if keep}
    return tuple(int(c) for c in (v0, t0, x0, y0))


def torus_smooth(part):
    """Eliminate the first two equations by smooth local coordinates."""
    polys = {i: sum(TERMS[i][j] for j in indices) for i, indices in part}
    poly = polys[2].subs(T**3, T)  # torus isogeny, T now denotes the cube
    if 1 in polys:
        g = polys[1].subs(T**3, T)
        if q in g.free_symbols:
            assert polys[0] == 4+s**2
            poly = sp.expand(poly.subs(q, sp.solve(g, q)[0])).subs(s**2, -4)
        else:
            assert g == -k*T-k*x*y
            poly = poly.subs(T, -x*y)
    if 0 in polys:
        assert polys[0] in (4+s**2, 4-z**2)
        if polys[0] == 4-z**2:
            # Simultaneous sign on z, x, y and R exchanges the two choices.
            poly = poly.subs(z, 2)
    poly = sp.expand(poly)
    assert poly.free_symbols <= {T, R, x, y}
    if len(sp.Add.make_args(poly)) == 1:
        assert poly != 0
        return "unit"
    if T in poly.free_symbols:
        assert sp.diff(poly, T, T).is_number and sp.diff(poly, T, T) != 0
        poly = sp.expand(poly.subs(T, sp.solve(poly.diff(T), T)[0]))
    variables = [v for v in (R, x, y) if v in poly.free_symbols]
    eqs = [poly, *(poly.diff(v) for v in variables), aux*sp.prod(variables)-1]
    gb = sp.groebner(eqs, aux, *variables, order="grevlex", domain=sp.QQ)
    assert list(gb) == [1]
    return "Groebner"


def boundary(active):
    check, cuts = Counter(), set()
    for part in candidates(active):
        if part[0] == (0, (0, 1, 2)):
            cuts.add(full_triangle(part))
            check["sections"] += 1
        else:
            check[torus_smooth(part)] += 1
    assert cuts == {(1, 1, 0, 1), (0, 1, 1, 1), (0, 1, 0, 1),
                    (1, 1, 1, 1), (1, 0, 1, 1)}
    assert check == {"sections": 5, "unit": 1, "Groebner": 14}
    print("Cases requiring a check", dict(check))


def character(m):
    a, b, c, d, e, f, g = m
    return (b+c+d+e+f+g) % 2, (f+g) % 2, a % 3


def differentials(facets):
    m = (1,)*7

    def tight(point):
        clearance = {v: dot(point, v)-d for v, d in facets.items()}
        assert min(clearance.values()) >= 0
        return {v for v, h in clearance.items() if not h}

    def shift(a, j, value):
        p = list(a)
        p[j] += value
        return tuple(p)

    a = shift(m, 5, 1)
    b = shift(m, 4, 1)
    assert not any(tight(p) for p in (m, a, b))
    assert {character(p) for p in (m, a, b)} == {(0, 0, 1), (1, 1, 1), (1, 0, 1)}
    e = [tuple(int(i == j) for j in range(7)) for i in range(7)]
    base = []
    for p, v in [(shift(a, 1, -1), e[1]), (shift(a, 2, -1), e[2]),
                 (shift(a, 4, -1), e[4]), (shift(b, 5, -1), e[5]),
                 (shift(shift(m, 6, -1), 3, 1), e[6]),
                 (shift(a, 1, 1), (-1, -1, -1, -2, 0, 0, -3))]:
        assert character(p) == (0, 1, 1) and tight(p) == {v}
        base.append(v)
    assert sp.Matrix(base).nullspace() == [sp.Matrix([-2, 0, 0, 1, 0, 0, 0])]
    assert character((-2, 0, 0, 1, 0, 0, 0)) == (1, 0, 1)
    print("Three interior forms, six facet forms, common direction R/T^2")


if __name__ == "__main__":
    inequalities, faces = facets_and_faces()
    differentials(inequalities)
    boundary(faces)
