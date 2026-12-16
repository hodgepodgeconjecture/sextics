"""Exact checks for cyclic-surface-orbits.md, from the assigned Fermat cylinder."""
from itertools import combinations, product

import numpy as np
import sympy as sp

from cyclic_surface_asymmetric import CORNERS, G, J, P, graph, names
from cyclic_surface_inertia import as_set, cartesian, generators, mod_scalar
from cyclic_surface_inertia_audit import TYPES, incidence
from cyclic_surface_nodes import LINES
from cyclic_surface_quadratic import CUTS, first, middle
from cyclic_surface_single import MOVES, label, match, word


# The inputs must hit single middle rows with coefficient s, even for b != 0.
TESTS = {
    "A": ("02", "001023 001320 003003", "251"),
    "B": ("13", "001203 001230 023100", "412"),
    "C": ("02", "001023 001320 003003", "031"),
    "D": ("13", "001203 023100 041010", "421"),
    "AB": ("02", "001023 001320 003003", "251"),
    "AC": ("34", "001023 030300 100221", "241"),
    "AD": ("13", "001203 001230 023100", "254"),
    "BC": ("02", "001023 001320 003003", "415"),
    "BD": ("13", "001203 001230 023100", "254"),
    "CD": ("04", "003003 021300 131001", "241"),
}


def periods():
    """Compute the colors twice, including oriented conjugates of the assignment."""
    assignment = match()
    inputs, groups = first(assignment), middle(assignment)
    assert len(inputs) == 67 and set(TESTS) == set(names)
    for k, (cut, chosen, expected) in TESTS.items():
        K, pair = CUTS[cut]
        corner = CORNERS[list(CUTS).index(cut)]
        assert k not in corner
        if cut == "04":
            assert k == "CD" and corner == ("D", "AD")
        else:
            assert all(sum(t in e for e in CORNERS[:8]) >= 2 for t in corner)
        rows = []
        for h in map(label, chosen.split()):
            assert h in inputs
            hits = []
            for y, chi in groups[K, pair].items():
                step = tuple(v-u for u, v in zip(h, y))
                coeff = tuple(move.get(step, 0) for move in MOVES)
                if any(coeff):
                    hits.append((y, chi, coeff))
            (y, chi, coeff), = hits
            assert coeff == (1, 0)
            # Independently form the corrected digits for this oriented y.
            c = [v+1 for v in y]
            r = sum(c[i] for i in K) % 6
            i, = set(pair) & set(K)
            j, = set(pair) - set(K)
            assert c[i] == r and c[j] == 6-r
            c[i] = c[j] = 0
            e = (c[0]+c[3]) % 6
            actual = (e if K[-1] == 4 else 0, e if K[-1] == 5 else 0,
                      c[1], c[2], c[4], c[5])
            assert chi == actual
            color = sum(d for slot, d in zip(LINES, actual) if k in slot) % 6
            assert color == generators()[names.index(k)] @ chi % 6
            rows.append((word(y), word(chi), color))
        colors = [z for y, chi, z in rows]
        assert word(colors) == expected and len(set(colors)) == 3
        # All three geometric sequences are nonzero and independent.
        # Specialize a primitive sixth root to 3 in F_7 as a second minor test.
        assert pow(3, 3, 7) == 6 and pow(3, 2, 7) != 1
        minor = sp.Matrix([[pow(3, t*c, 7) for c in colors] for t in range(3)])
        assert minor.det() % 7
        print(k, cut, chosen, "->", *(y for y, chi, z in rows), "colors", expected)


def quotient():
    """Test all stabilizers, both product models and the ten actual center sets."""
    gen = generators()
    matrix, actions = incidence()
    assert set(TYPES) == set(names)
    for k in names:
        cyclic = as_set(mod_scalar(cartesian(1) @ gen[[names.index(k)]]))
        assert len(cyclic) == 6
        for i, j in combinations(range(10), 2):
            if not graph[i, j]:
                continue
            stabilizer = as_set(mod_scalar(cartesian(2) @ gen[[i, j]]))
            assert len(stabilizer) == 36
            assert len(cyclic & stabilizer) == (6 if k in (names[i], names[j]) else 1)
        if k not in ("AB", "CD"):
            continue
        assert all(k not in corner for corner in CORNERS)
        other = "CD" if k == "AB" else "AB"
        i, j = map(names.index, other)
        # The two surviving pencils contract three disjoint (-1)-curves.
        contracted = {names[t] for t in range(10)
                      if (P[[i, j], :] * G * J[t, :].T).is_zero_matrix}
        assert contracted == {*k, other}
        assert P[i, :]*G*P[j, :].T == sp.Matrix([[1]])
        assert all(not graph[names.index(u), names.index(v)]
                   for u, v in combinations(contracted, 2))
        # Compute the image genus and square for every individual curve.
        counts = {}
        for l, t in enumerate(TYPES):
            indices = np.arange(36*l, 36*l+36)
            orbit = [indices]
            for _ in range(5):
                orbit.append(actions[k][orbit[-1]])
            assert np.array_equal(actions[k][orbit[-1]], indices)
            n = 1 if t == k or t in contracted else 6
            assert all(len(set(col)) == n for col in zip(*orbit))
            fiber = np.zeros((36, 360), dtype=np.int64)
            for perm in orbit:
                fiber[np.arange(36), perm] = 6 if t == k else 1
            square = -36 if t == k else -6 if n == 6 else -1
            assert np.all(np.diag(fiber @ matrix @ fiber.T) == 6*square)
            degree, genus, ram = (6, 0, 30) if t in contracted else (1, 10, 0)
            assert degree*(2*genus-2)+ram == 18
            counts[square] = counts.get(square, 0)+36//n
        assert counts == {-36: 36, -1: 108, -6: 36}
        print(k, "images by square", counts, "active", 8*36, "optional at most", 2*36)


def pencils():
    """All simultaneous numerical tests needed for arbitrary one-type coefficients."""
    plane = sp.Matrix([[1, 0, 0, 0, 0]])
    active = {t for c in CORNERS[:8] for t in c}
    assert set(names)-active == {"AB", "CD"}
    assert all(P[i, :]+J[i, :] == plane for i in range(4))
    gen = generators()
    covered = positive = 0
    for i, k in enumerate(names):
        star = [t for t in range(10) if graph[i, t]]
        assert len(star) == 4
        has_pair = any({names.index(t) for t in e} <= set(star) for e in CORNERS[:8])
        assert has_pair == (k in active)
        # Each of these inertias really fixes all 36 curves over k.
        assert len(as_set(mod_scalar(cartesian(4) @ gen[star]))) == 216
        for p in range(4):
            if len(k) == 2:
                indices = [i, *map(names.index, k)]
                target = P[p, :]+J[p, :]
            elif i == p:
                indices = [i]+[t for t in star if len(names[t]) == 2 and names[t] in active]
                target = P[p, :]+J[names.index("CD" if i < 2 else "AB"), :]
            else:
                indices = [i, names.index("".join(sorted(k+names[p])))]
                target = P[p, :]
            assert len(indices) in (2, 3) and set(indices) <= set(star)
            assert sum((J[t, :] for t in indices), sp.zeros(1, 5)) == target
            covered += 1
            positive += has_pair
    assert (covered, positive) == (40, 32)
    print("Excluded with irreducible branch:", covered,
          "and with irreducible contributing part by the active-pair test:", positive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    quotient()
    periods()
    pencils()
