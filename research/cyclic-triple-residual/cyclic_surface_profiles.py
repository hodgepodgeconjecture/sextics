"""Exact checks for Section 6 of cyclic-surface-nodes.md, with no LP solver."""
from collections import Counter
from itertools import product

import numpy as np
import sympy as sp

from cyclic_surface_boundary import first
from cyclic_surface_nodes import LINES, TRIPLES, VERTICES, charts
from cyclic_surface_quadratic import CUTS, middle
from cyclic_surface_single import MOVES, label, match


TYPES = list(VERTICES)+["AC", "AD", "BC", "BD"]
CORNERS = [("B", "BD"), ("B", "BC"), ("A", "AC"), ("A", "AD"),
           ("AD", "BC"), ("D", "AD"), ("C", "BC"), ("AC", "BD"),
           ("C", "AC"), ("D", "BD")]
INC = np.array([[int(j in pair) for j in TYPES] for pair in CORNERS])
COUNTS = INC.sum(axis=0)
MASKS = np.array(list(product((0, 1), repeat=8)))


def curve(a, points):
    return [a]+[int(j in points) for j in VERTICES]


# Coordinates a H - sum b_i E_i.
J = np.array([[-v for v in curve(0, k)] for k in VERTICES]
             + [curve(1, k) for k in TYPES[4:]])
TESTS = np.array([curve(1, k) for k in VERTICES]
                 + [curve(2, VERTICES), curve(1, "")]
                 + [curve(2, VERTICES.replace(k, "")) for k in VERTICES])
PAIR = TESTS @ np.diag([1, -1, -1, -1, -1])
IP = PAIR @ J.T
POLE = (PAIR @ TESTS[:4].T).max(axis=1)
DECOMP = [MASKS[(MASKS @ J == t).all(axis=1)] for t in TESTS]


def bounds(lower):
    return np.array([max(d @ lower) for d in DECOMP])


# All weights are scaled by 10. Additional rational witnesses supplement
# the integral grid. Only the verified inequalities matter for the proof.
EXTRA = [
    [9]*4+[11]*4, [5]*8,
    [12, 6, 6, 4, 10, 8, 6, 6], [5, 8, 0, 5, 16, 6, 13, 6],
    [6, 12, 4, 6, 6, 6, 8, 10], [8, 5, 5, 0, 6, 13, 6, 16],
    [13, 13, 6, 5, 8, 6, 5, 8], [16, 12, 4, 6, 6, 6, 8, 10],
    [12, 16, 6, 4, 10, 8, 6, 6],
    [14, 0, 0, 4, 8, 18, 20, 0], [20, 15, 0, 0, 5, 5, 5, 0],
    [0, 14, 4, 0, 0, 20, 18, 8], [20, 20, 0, 0, 0, 6, 16, 2],
    [15, 20, 0, 0, 0, 5, 5, 5], [20, 20, 0, 0, 2, 16, 6, 0],
    [18, 18, 0, 0, 4, 4, 4, 4],
]
WEIGHTS = np.vstack([10*np.array(list(product(range(3), repeat=8))), EXTRA])
COST = 6*WEIGHTS @ IP.T + 10*POLE
INCIDENT = WEIGHTS @ INC.T


def rank_two():
    # Fix one component over the line in the second column.
    # The vertex in the third column generates the cyclic orbit of six points.
    data = [
        ("02", "BD", "D", "001023 021003", "100014 100131"),
        ("04", "AD", "A", "003003 021300", "001230 010140"),
        ("05", "BC", "C", "104001 120111", "021210 100311"),
        ("34", "AD", "D", "001023 030300", "003210 111021"),
        ("45", "AD", "A", "001230 030003", "003003 041010"),
        ("45", "BC", "B", "001230 030003", "003003 010113"),
    ]
    a = match()
    images, groups = first(a), middle(a)
    for cut, line, vertex, first_pair, second_pair in data:
        corner = CORNERS[list(CUTS).index(cut)]
        assert line in corner and vertex in line and vertex not in corner
        inertia = {k: tuple(int(l in TRIPLES[k]) for l in range(6))
                   for k in VERTICES}
        inertia.update({k: tuple(int(l == k) for l in LINES) for k in LINES})
        # Modulo a common scalar the three inertia generators are independent.
        def point(e):
            v = [sum(x*y for x, y in zip(e, z)) % 6 for z in
                 zip(*(inertia[k] for k in (*corner, vertex)))]
            return tuple((u-v[0]) % 6 for u in v)
        assert len({point(e) for e in product(range(6), repeat=3)}) == 216
        for move, pair in enumerate((first_pair, second_pair)):
            colors = []
            for name in pair.split():
                h = label(name)
                assert h in images
                hits = []
                for y, chi in groups[CUTS[cut]].items():
                    step = tuple(v-u for u, v in zip(h, y))
                    coeff = tuple(d.get(step, 0) for d in MOVES)
                    if any(coeff):
                        hits.append((coeff, sum(chi[k] for k in TRIPLES[vertex]) % 6))
                (coeff, color), = hits
                assert coeff[move] and (move == 1 or not coeff[1])
                colors.append(color)
            assert len(set(colors)) == 2
            print(cut, line, vertex, "SB"[move], pair, colors)


def check_conic():
    x, y, z = sp.symbols("x y z")
    f = x*y-y*z+z**2
    assert sp.hessian(f, (x, y, z)).det() != 0
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (0, 1, 1)]
    assert [f.subs(dict(zip((x, y, z), p))) for p in pts] == [0, 0, 1, 1, 0]
    # AC, BD have contact two at A,B. AD, BC meet the conic also at X.
    assert f.subs(y, 0) == z**2 and f.subs(x, z) == z**2
    assert f.subs(y, z) == x*z and sp.expand(f.subs(x, 0)-z*(z-y)) == 0


def local_test(r, mask):
    # Both boundary components are in the branch at a two-point center.
    thin = INC.T @ (r == 1).astype(int)
    for j, k in [(1, 7), (3, 5), (1, 6), (0, 5), (5, 6), (6, 5)]:
        if mask[j] and mask[k] and thin[j] == COUNTS[j] and thin[k] >= 2:
            p, = np.flatnonzero(INC[:, j]*INC[:, k])
            assert r[p] == 1 and list(CUTS)[p] in ("02", "04", "05", "34", "45")
            return True
    return False


def conic_test(r, mask, b):
    assert tuple(r) == tuple(map(int, "2121211000"))
    assert tuple(mask) in [tuple(map(int, x)) for x in ("00000110", "11000110")]
    conic = np.array(curve(2, "AB"))
    twice_weights = np.array([1, 1, 0, 0, 1, 1, 1, 1])
    assert (INC @ twice_weights + 2*(r == 2) >= 4*(r-1)).all()
    assert (3*b - POLE - 3*IP @ twice_weights - 6*PAIR @ conic > 0).all()
    # The conic misses 04. The other branch at 04 is nonboundary.
    assert r[5] == 1 and mask[5] and not mask[3]
    assert INC[:, 5] @ (r == 1).astype(int) == 2


def profiles():
    centers, required = charts()
    assert centers == set(CORNERS) and required == set(CORNERS[:7])
    assert list(CUTS) == ["02", "05", "13", "34", "45", "04", "35", "12"]
    assert list(map(len, DECOMP)) == [2]*5+[4]+[3]*4
    assert POLE.tolist() == [1]*6+[2]*4
    assert WEIGHTS.min() == 0
    counts = Counter()
    for vals in product(*([(1, 2)]*7+[(0, 1, 2)]*3)):
        r = np.array(vals)
        sums = r @ INC
        possible = (INC[r == 0].sum(axis=0) == 0).astype(int)
        # The m=3 lower bound works simultaneously for all m >= 3.
        low3 = 3*sums-(COUNTS+1)*possible
        ok = (INCIDENT >= 10*r).all(axis=1)
        assert (COST[ok] < 20*bounds(low3)).all(axis=1).any()
        counts["m>=3"] += 1

        # For m=2 divide first by all the two-point centers.
        cost = COST[(INCIDENT >= 20*(r-1)).all(axis=1)]
        low = 2*sums-(COUNTS+1)*possible
        if (cost < 30*bounds(low)).all(axis=1).any():
            counts["uniform comparison"] += 1
            continue
        counts["profiles split by mask"] += 1
        for mask in MASKS:
            if (mask > possible).any():
                counts["disjoint"] += 1
                continue
            low = 2*sums-(COUNTS+1)*mask
            b = bounds(low)
            if (cost < 30*b).all(axis=1).any():
                counts["comparison"] += 1
            elif any(((d @ (1-mask) == 0) & (d @ low < bound)).any()
                     for d, bound in zip(DECOMP, b)):
                counts["inconsistent"] += 1
            elif local_test(r, mask):
                counts["rank two"] += 1
            else:
                conic_test(r, mask, b)
                counts["conic"] += 1
    print(dict(counts))
    assert counts["m>=3"] == 3456
    assert counts["profiles split by mask"] + counts["uniform comparison"] == 3456
    assert counts == {"m>=3": 3456, "uniform comparison": 3408,
                      "profiles split by mask": 48, "comparison": 9327,
                      "inconsistent": 166, "disjoint": 2768, "rank two": 25,
                      "conic": 2}


if __name__ == "__main__":
    check_conic()
    rank_two()
    profiles()
