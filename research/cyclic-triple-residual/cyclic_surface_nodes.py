"""Incidences on the six-line plane and numerical checks for cyclic-surface-nodes.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import sympy as sp

from cyclic_surface_quadratic import CUTS
from cyclic_surface_single import K4, K5, neighbors


# Coordinates on the plane are z1^6, z4^6, z5^6.
# Slot order in the scaling group is y4, y5, z1, z2, z4, z5.
FORMS = sp.Matrix([[-1, -1, 0], [-1, 0, -1], [1, 0, 0],
                   [-1, -1, -1], [0, 1, 0], [0, 0, 1]])
VERTICES = "ABCD"
TRIPLES = dict(zip(VERTICES, [(0, 2, 4), (0, 3, 5), (1, 2, 5), (1, 3, 4)]))
LINES = ["".join(k for k in VERTICES if j in TRIPLES[k]) for j in range(6)]


def incidence():
    assert LINES == ["AB", "CD", "AC", "BD", "AD", "BC"]
    corners = set()
    for i, j in combinations(range(6), 2):
        v = FORMS.row(i).cross(FORMS.row(j)).T
        assert any(v)
        corners.add(tuple(k for k, a in enumerate(FORMS*v) if a == 0))
    assert corners == set(TRIPLES.values()) | {(0, 1), (2, 3), (4, 5)}
    assert sum(len(z) == 3 for z in corners) == 4
    return corners


def charts():
    corners = incidence()
    centers = set()
    used = set()
    for K in (K4, K5):
        t = K[-1]
        slots = [t-4, 2, 3, t-4, 4, 5]
        left, right = "AB" if t == 4 else "CD"
        for i, j, P in neighbors(K):
            if len(P) != 2:
                continue
            if i == 0:
                corner = (right, LINES[slots[j]])
            elif j == 3:
                corner = (left, LINES[slots[i]])
            else:
                pair = tuple(sorted((slots[i], slots[j])))
                if pair not in corners:
                    assert any(set(pair) < set(triple) for triple in TRIPLES.values())
                    assert not any(k == K and p == P for k, p in CUTS.values())
                    continue
                corner = tuple(sorted(LINES[k] for k in pair))
            x, y = corner
            assert (x in y) if len(x) == 1 else not (set(x) & set(y))
            centers.add(corner)
            if (K, P) in CUTS.values():
                used.add(corner)
    assert len(centers) == 10 and len(used) == 8
    assert centers-used == {("C", "AC"), ("D", "BD")}
    required = used-{("AC", "BD")}
    counts = Counter(k for corner in required for k in corner)
    assert [counts[v] for v in VERTICES] == [2, 2, 1, 1]
    assert counts["AD"] == counts["BC"] == 3
    print("Required incidence counts", sorted(counts.items()))
    print("All corner sets", sorted(centers), "point count", len(centers)*216)
    return centers, required


def intersections():
    # Each boundary component has degree 36 over a rational (-1)-curve.
    # Each point above a corner has ramification indices 6,6.
    assert 6**5 == 36*36*6
    assert 6**5 == 216*6*6
    assert -36//6 == -6
    assert -2*36+3*6*(6-1) == 2*10-2
    # Blowup-locus intersections in the nodal test. For an included curve
    # count the other branch once, for an external curve count both branches.
    for n in (1, 2, 3):
        lower = min(-6+6*n, 2*6*n)
        assert lower == 6*(n-1)
    # Degree on the plane of every boundary curve against the four pencils.
    for v in VERTICES:
        deg = {u: int(v == u) for u in VERTICES}
        deg.update({e: 1-int(v in e) for e in LINES})
        assert set(deg.values()) == {0, 1}
        assert all(1-deg[e] == sum(deg[i] for i in e) for e in LINES)
    print("Eight boundary types tested, with three required corners on AD and BC.")


def multiple(centers):
    counts = Counter(k for corner in centers for k in corner)
    assert all(counts[k] == 2 for k in VERTICES)
    edges = sorted(k for k in LINES if counts[k])
    assert edges == ["AC", "AD", "BC", "BD"]
    assert all(counts[k] == 3 for k in edges)
    assert all(sum(k in e for e in edges) == 2 for k in VERTICES)
    assert all(x in edges or y in edges for x, y in centers)
    # In the included-boundary case each lower bound is affine in the
    # maximum root multiplicity, with strictly negative slope.
    def bounds(m, r, high):
        w, one = F(high, 2), F(1, 6)
        return (7*r-F(10, m)-4*w-one, 2*r-F(3, m)-w-one,
                5*r-F(7, m)-3*w-one,
                6*r-F(8, m)+F(high-r, 6)-4*w-one)

    for m in (2, 3):
        bottom = bounds(m, 2, 4)
        assert min(bottom) > 0
        assert all(x > y for x, y in zip(bounds(m, 2, 3), bottom))
        assert all(x > y for x, y in zip(bounds(m, 3, 6), bottom))
        assert max(1+F(24*j, m) for j in range(1, m)) < 18
        print("Degree", m, "bounds at r=2, maximum=4", *bottom)
    assert min(bounds(3, 1, 1)) > 0
    last = bounds(4, 1, 2)
    assert last == (F(1, 3), F(1, 12), F(1, 12), 0)
    for x, delta in zip(last, (-4, -3, -1, 4)):
        assert x+F(delta, 100) > 0
    print("Degree four endpoint passes with adjustment 1/100.")
    m, r, j = sp.symbols("m r j")
    assert sp.expand((m*r-2)*(m-1)-(-2*m+m*r*(m-1))) == 2
    assert sp.expand(m*r-2-((m-j)*r-1)) == j*r-1
    # Transformation of the two coefficients in the exceptional chart.
    a, b, s = sp.symbols("a b s")
    ap, bp = a/s, a-s*b
    assert sp.expand(ap-bp/s) == b
    print("The zero count on the covering curve exceeds the canonical degree by two.")


if __name__ == "__main__":
    all_centers, _ = charts()
    intersections()
    multiple(all_centers)
