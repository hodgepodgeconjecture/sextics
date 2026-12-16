"""Quotients by a component stabilizer, period minors and intersection bounds."""
from itertools import combinations, product

import sympy as sp

from cyclic_surface_inertia import (
    CORNERS, LINES, as_set, cartesian, generators, graph, mod_scalar, names,
)
from cyclic_surface_quadratic import CUTS, first, middle
from cyclic_surface_single import MOVES, label, match, word


def quotient():
    gen = generators()

    def subgroup(cols):
        return as_set(mod_scalar(cartesian(len(cols)) @ gen[cols]))

    groups = {k: subgroup([j for j in range(10) if graph[i, j]])
              for i, k in enumerate(names)}
    for k, other in [("AB", "CD"), ("CD", "AB")]:
        star = [*k, k, other]
        H = groups[k]
        assert len(H) == 216
        for triple in combinations(star, 3):
            assert subgroup(list(map(names.index, triple))) == H
        # The two independent ratios give precisely this quotient.
        r, s = ((2, 4), (3, 5)) if k == "AB" else ((2, 5), (3, 4))
        def fixes(a, pair):
            t, u = pair
            return a[t] == (a[u] if u < 5 else 0)

        assert {tuple(a) for a in cartesian(5) if fixes(a, r) and fixes(a, s)} == H
        for i, j in combinations(range(10), 2):
            if graph[i, j]:
                assert len(H & subgroup([i, j])) == 6**sum(names[t] in star for t in (i, j))
        for i, t in enumerate(names):
            assert len(H & subgroup([i])) == (6 if t in star else 1)
            assert len(H & groups[t]) == (216 if t == k else 36 if t in star else 6)
        sizes = [len(H)//len(H & subgroup(list(map(names.index, e)))) for e in CORNERS]
        assert sizes == ([36]*4+[216]*6 if k == "AB" else [216]*5+[36, 36, 216, 36, 36])
        print(k, "stabilizer", len(H), "orbit sizes", sizes)


def grid():
    # On Bl_{two opposite corners}(P1 x P1), then blow up the 36 grid points.
    form = sp.diag(1, 1, *([-1]*38))
    form[:2, :2] = sp.Matrix([[0, 1], [1, 0]])
    basis = sp.eye(40)
    u, v, a, b = basis[:4, :].tolist()
    u, v, a, b = map(sp.Matrix, (u, v, a, b))
    pencils = [u, v, u+v-a-b]
    anticanonical = sum(pencils, sp.zeros(40, 1))
    E = basis[:, 4:]
    exceptional = E * sp.ones(36, 1)
    K = exceptional-anticanonical
    lines = []
    for h, f in enumerate(pencils):
        for i in range(6):
            block = [6*x+y for x, y in product(range(6), repeat=2)
                     if (x, y, (x+y+1) % 6)[h] == i]
            assert len(block) == 6
            lines.append(f-E[:, block]*sp.ones(6, 1))
    L = sp.Matrix.hstack(*lines)
    B = L * sp.ones(18, 1)
    assert L.T*form*L == -6*sp.eye(18)
    assert E.T*form*E == -sp.eye(36)
    assert B == 6*anticanonical-3*exceptional
    assert K+B == anticanonical+sp.Rational(2, 3)*B
    assert (K.T*form*K)[0] == -30
    assert ((K+B).T*form*(K+B))[0] == 6
    assert 3*(42-36)-6 == 12
    # e_orb(B + alpha * C) from strata, including self-nodes of C.
    alpha, k, l, a2, n = sp.symbols("alpha k l a2 n")
    genus_term = k+a2-2*n
    euler = 42-2*18+alpha*(genus_term+l)+alpha**2*n
    log_square = 6+2*alpha*(k+l)+alpha**2*a2
    bound = 12+alpha*(k+l+(3-alpha)*a2-(6-3*alpha)*n)
    assert sp.expand(3*euler-log_square-bound) == 0
    print("36 exceptional, 18 disjoint (-6)-curves, logarithmic defect 12")


def arithmetic():
    a = match()
    inputs, groups = first(a), middle(a)
    for kind, cut, chosen, expected in (
            ("AB", "02", "001023 001320 003003 003300", "2514"),
            ("CD", "04", "003003 021300 131001 010140", "2415")):
        colors = []
        for h in map(label, chosen.split()):
            assert h in inputs
            hits = []
            for y, chi in groups[CUTS[cut]].items():
                step = tuple(v-u for u, v in zip(h, y))
                pair = tuple(G.get(step, 0) for G in MOVES)
                if any(pair):
                    hits.append((chi[LINES.index(kind)], pair))
            (color, pair), = hits
            assert pair == ((0, -1) if word(h) == "010140" else (1, 0))
            colors.append(color)
        assert word(colors) == expected and len(set(colors)) == 4
        minor = sp.Matrix([[pow(3, j*z, 7) for z in colors] for j in range(4)])
        assert minor.det() % 7
        print(kind, cut, chosen, "colors", expected, "coefficients",
              "s s s s" if kind == "AB" else "s s s -b")
    # Minimum sum of four distinct nonnegative orders and a nonzero leading term.
    assert min(sum(c) for c in combinations(range(7), 4)) == 6
    assert sp.Matrix([[pow(3, j*z, 7) for z in range(4)] for j in range(4)]).det() % 7


def contradiction():
    # A positive combination of the necessary inequalities is strictly negative.
    r, w, t, m, n = sp.symbols("r w t m n")
    genus = 3*r-w+t-m+432-2*n
    log = 5184+3*r+5*w+sp.Rational(5, 2)*(t-m)-sp.Rational(9, 2)*n
    rank = w-8*r-3*t
    points = m+n-1728
    # First 2*w <= r - 3888. Then eliminate t and w in the log bound.
    adj = sp.expand(3*genus+rank+3*points)
    assert adj == r-2*w-3888-3*n
    bound = sp.expand(log+sp.Rational(5, 6)*rank+sp.Rational(5, 2)*points)
    assert bound == 864-sp.Rational(11, 3)*r+sp.Rational(35, 6)*w-2*n
    final = sp.expand(12*bound+35*adj)
    assert final == -125712-9*r-129*n
    print("Necessary nonnegative expression:", final)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    quotient()
    grid()
    arithmetic()
    contradiction()
