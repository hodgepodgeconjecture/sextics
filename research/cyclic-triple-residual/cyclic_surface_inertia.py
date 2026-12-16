"""Exact checks for cyclic-surface-inertia.md. Run with assertions enabled."""
from itertools import combinations, product

import numpy as np

from cyclic_surface_asymmetric import (
    CORNERS, CUTS, J, LINES, P, TRIPLES, core, edges, graph, names, period_checks,
)


def generators():
    """Generators at each type in slot order modulo common scalars."""
    return np.array([[int(j in TRIPLES[k]) for j in range(6)]
                     if len(k) == 1 else [int(k == t) for t in LINES]
                     for k in names], dtype=np.int64)


def mod_scalar(x):
    return (x[..., :-1]-x[..., -1:]) % 6


def cartesian(d):
    return np.array(list(product(range(6), repeat=d)), dtype=np.int64)


def as_set(rows):
    return set(map(tuple, rows))


def group_data():
    """Check fixed points, six-element orbits, grid coordinates and dimensions."""
    gen = generators()
    chars = cartesian(5)
    chars = np.column_stack([chars, -chars.sum(axis=1) % 6])
    pairing = chars @ gen.T % 6
    ann = []
    for i in range(10):
        star = [j for j in range(10) if graph[i, j]]
        assert len(star) == 4
        a = set(np.flatnonzero((pairing[:, star] == 0).all(axis=1)))
        assert len(a) == 36
        ann.append(a-{0})

    corner = {}
    for i, j in edges:
        points = as_set(mod_scalar(cartesian(2) @ gen[[i, j]]))
        assert len(points) == 36
        for k in range(10):
            cyclic = as_set(mod_scalar(cartesian(1) @ gen[[k]]))
            assert len(cyclic & points) == (6 if k in (i, j) else 1)
        corner[i, j] = ann[i] & ann[j]
        assert len(corner[i, j]) == 5
    assert len(set.union(*corner.values())) == 75

    # On each type the three pencils on its 36 components are the two
    # coordinate partitions and a sum partition, up to reversing coordinates.
    rest = []
    for i in range(10):
        groups = [v for e, v in corner.items() if i in e]
        assert len(groups) == 3
        residual = ann[i]-set.union(*groups)
        assert len(residual) == 20
        rest.append(residual)
        forms = []
        for group in groups:
            u = next(chars[a] for a in sorted(group)
                     if len(as_set(cartesian(1) @ chars[[a]] % 6)) == 6)
            forms.append(u)
        rows = as_set(chars @ np.array(forms).T % 6)
        assert len(rows) == 36
        assert any(rows == {(x, y, (a*x+b*y) % 6)
                            for x, y in product(range(6), repeat=2)}
                   for a, b in product((1, -1), repeat=2))
    assert len(set.union(*rest)) == 200
    assert len(set.union(*ann)) == 275
    assert sum(range(6)) % 6 == 3
    print("10 grids with row, column and sum groups. Corner orbit sizes 1 or 6.")
    return pairing, rest, corner


def pencil_checks(pairing, rest, corner):
    """Locate aligned cuts and the fixed part inside the arrangement span."""
    lower, pointwise = period_checks()
    assert list(CUTS) == ["02", "05", "13", "34", "45", "04", "35", "12"]
    expected = {"A": ["04"], "B": ["35"], "C": ["05", "13"], "D": ["02", "34"]}
    optional = CORNERS[8:]
    found = []
    for h, pencil in enumerate(P.tolist()):
        aligned = [(names[i], names[j]) for i, j in edges if list(J[i, :]+J[j, :]) == pencil]
        assert len(aligned) == 3
        labels = []
        for cut, pair in zip(CUTS, CORNERS):
            if pair not in aligned:
                continue
            labels.append(cut)
            i, j = map(names.index, pair)
            if pair not in core:
                assert pair in (("C", "BC"), ("D", "AD"))
                assert sum(names[i] in e for e in optional) == 1
                assert sum(names[j] in e for e in CORNERS[:8]) == 3
                assert sum(names[i] in e for e in CORNERS[:8]) == 1
                assert int(216*pointwise[i]) == {"04": 180, "35": 144}[cut]
                assert lower[i] == pointwise[i]
            else:
                assert all(sum(k in e for e in CORNERS[:8]) >= 2 for k in pair)
            fixed = set(np.flatnonzero((pairing[:, [i, j]] == 0).all(axis=1)))
            assert [len(v & fixed) for v in rest] == [
                20 if k in (i, j) else 0 for k in range(10)]
            assert all(len(v & fixed) == (5 if set(e) & {i, j} else 0)
                       for e, v in corner.items())
            assert 5+sum(len(v & fixed) for v in rest) == 45
            assert 5+sum(len(v & fixed) for v in rest+list(corner.values())) == 70
            found.append((cut, pair))
        assert labels == expected[names[h]]
        print("Pencil", names[h], "active fiber corners", *labels)
    assert len(found) == 6


def orbit_costs():
    """All inequalities here use denominators dividing 50."""
    # If every selected intersection is with the invariant subcollection,
    # the five translates give one contact each, and r-1 give an extra one.
    # The cost is 2r-(5r+r(r-1))/5. Without the extra charge it is
    # r-2r(r-1)/5. Multiply both expressions by five.
    assert max(r*(7-2*r) for r in range(7)) == 6
    assert max(r*(6-r) for r in range(7)) == 9
    # For an arbitrary subcollection, without the invariance improvement.
    assert max(2*r*(6-r) for r in range(7)) == 18
    for r in range(7):
        for s in range(r+1):
            # s of the r mixed intersections are with a fixed divisor.
            assert 5*(r+s)-(2*r*(r-1)+s*(6-r)) <= 9
    # Partial orbits meeting X. Of r contacts with G, d come from D.
    for r in range(6):
        for d in range(r+1):
            assert 5*d*(r-1) >= -30+6*r+14*d
            assert d*(r-1) >= 8*d-20
    print("Six-point losses", "6/5 and 9/5")


def orientations():
    """Two positive squares with too small a mutual intersection are impossible."""
    c = np.arange(2161, dtype=np.int64)

    def bound(n):
        return np.maximum(60*n-864, 50*n+10*c-1296)

    for total in (144, 180, 216):
        possible = []
        for n in range(total//2+1):
            if np.any(bound(n)*bound(total-n) <= 100*c*c):
                possible.append(n)
        assert max(possible) == (14 if total == 216 else 15)
    assert 30*129-432 > 0
    # At most three missing curves would give at most three full groups
    # and 18*18 on the others. Each point on X costs at least seven.
    assert 7*129 > 2*18*18
    assert 14*129-36*6 > 6*120
    print("Dominant side has at least 201, 165 or 129 incidences.")


def hodge(n, a, b, v, w):
    """Nonnegative integer intersection counts, all products in int64.

    x is a lower bound on 10 X^2. z below is a lower bound on 25 D^2.
    Counts cannot exceed 2160. Together with v,w <= 432 this keeps the
    absolute values of the intermediate products below 10^10.
    """
    assert v in (216, 432) and w in (216, 432)
    c = np.arange(2161, dtype=np.int64)[None, :]
    y = np.arange(5*v//6+1, dtype=np.int64)[:, None]
    x = np.maximum(60*n-2*w, 50*n+10*c-6*w)
    assert x.min() > 0
    allowed = ((c+y <= 2160) & (10*(c+y)**2 >= x*np.maximum(b, c)))
    assert allowed.any()
    # A linear function minus a convex square is concave. Split at the
    # two kinks t=a and u=(35v+18y)/78. On the integer intervals it
    # suffices to test endpoints, rounding both ways at the second kink.
    lo = (35*v+18*y)//78
    best = 10**10
    for t in (np.minimum(c, a), c):
        for u in (0, np.minimum(y, lo), np.minimum(y, lo+1), y):
            z = 25*np.maximum(a, t)+np.maximum(-5*v+6*y+14*u, 40*u-50*v//3)
            margin = x*z-250*(t+u)**2
            best = min(best, int(margin[allowed].min()))
    print("n,a,b,v,w", n, a, b, v, w, "minimum scaled determinant", best)
    assert best > 0
    return best


def other_pencils():
    """Active-point totals and zero count for a contributing union."""
    totals = []
    for k in names:
        totals.append(sum(value for corner, value in zip(
            CORNERS, (216, 216, 216, 216, 216, 180, 144, 216)) if k in corner))
    assert totals == [432, 432, 144, 180, 0, 432, 612, 576, 432, 0]
    assert 1620+1296 == 2916


def contributing_curve():
    """Pencil tests when just the contributing part is irreducible."""
    assert 7*144-36*6 > 6*120
    result = []
    for i in range(10):
        fixed = {names[j] for j in range(10) if graph[i, j]}
        usable = sorted({names.index(k) for e in CORNERS[:8] if set(e) <= fixed
                         for k in e})
        excluded = ""
        for p in range(4):
            for size in (2, 3):
                if any(list(sum((J[j, :] for j in js), -P[p, :]))
                       in J.tolist()+[[0]*5] for js in combinations(usable, size)):
                    excluded += names[p]
                    break
        result.append(excluded)
    assert result == ["ACD", "BCD", "B", "A", "", "BCD", "ABCD", "ABCD", "ACD", ""]
    assert sum(map(len, result)) == 22
    print("Irreducible contributing part with zero group sums: 22 exclusions.")


def irreducible(pairing, rest, corner):
    """All simultaneous fixed spaces and the intersection-norm estimates."""
    points = np.array([216*sum(k in e for e in CORNERS[:8]) for k in names])
    assert sum(points) == 2*1728
    assert 4*1728+2*44 == 7000
    costs = 7000-2*points
    active = set(np.flatnonzero(points))
    lines = sorted(i for i in active if i >= 4)
    assert [names[i] for i in lines] == ["AC", "AD", "BC", "BD"]
    tests = []
    plane = 1, 0, 0, 0, 0
    all_pencils = set(range(4))
    for i in range(4):
        adjacent = [j for j in lines if graph[i, j]]
        assert len(adjacent) == 2
        other = names.index("CD" if i < 2 else "AB")
        assert J[i, :]+J[adjacent[0], :]+J[adjacent[1], :] == P[i, :]+J[other, :]
        tests.append(([i]+adjacent, {i}))
        # Lower degree bound when the pole pencil is the opposite vertex.
        assert 2*J[i, :]+J[adjacent[0], :]+J[adjacent[1], :] == (
            P[i ^ 1, :]+J[i ^ 1, :]+J[other, :])
        degree = int(costs[i]+(sum(costs[adjacent])+2*points[i ^ 1])//2)
        assert degree == (12488 if i < 2 else 12704)
    for line in lines:
        i, j = map(names.index, names[line])
        assert tuple(J[i, :]+J[j, :]+J[line, :]) == plane
        tests.append(([i, j, line], all_pencils))
        for u, v in ((i, j), (j, i)):
            assert J[u, :]+J[line, :] == P[v, :]
            tests.append(([u, line], {v}))
    assert len(tests) == 16
    ruled_out = set()
    counts = [0, 0]
    for T, pencils in tests:
        assert set(T) <= active
        # Order three elements, on a character specified by its six digits.
        m = np.count_nonzero(pairing[:, T] % 3, axis=1)
        fixed = lambda chars: int(np.count_nonzero(m[sorted(chars)] == 0))
        dim = 5+sum(map(fixed, rest))+sum(map(fixed, corner.values()))
        # Negative form is 6 on residual coefficients and at most 12 on
        # the pair of group spaces at a corner. Take the largest multiplier
        # at each type separately, in units of 6.
        per_type = []
        for i, r in enumerate(rest):
            candidates = [int(max(m[sorted(r)]))]
            candidates.extend(2*int(max(m[sorted(c)]))
                              for e, c in corner.items() if i in e)
            per_type.append(max(candidates))
            if per_type[-1] == 0:
                ruled_out.update((i, p) for p in pencils)
        scale = 4*3*6*9//2
        if len(T) == 2:
            assert dim == 96 and sum(per_type) == 24
            assert scale*24 == 7776 and sum(costs[T]) >= 11840
            assert 7776*6**2 < 11840*5**2
        else:
            assert dim == 64 and sum(per_type) == 32
            assert scale*32 == 10368 and sum(costs[T]) >= 17976
            assert 10368*13**2 < 17976*10**2
        counts[len(T)-2] += 1
    assert counts == [8, 8]
    assert all(tuple(P[i, :]+J[i, :]) == plane for i in range(4))
    assert len(ruled_out) == 28
    assert {(i, p) for i in range(10) for p in range(4)}-ruled_out == (
        {(i, i ^ 1) for i in range(4)}
        | {(names.index(k), p) for k in ("AB", "CD") for p in range(4)})
    for k in ("AB", "CD"):
        assert any(graph[names.index(k), j] == 1 for j in active)
    print("Irreducible branch: 8 pairs of dimension 96, 8 triples of dimension 64.")
    print("Single types and pole pencils: 28 exclusions, 12 degree bounds.")


if __name__ == "__main__":
    data = group_data()
    pencil_checks(*data)
    other_pencils()
    contributing_curve()
    irreducible(*data)
    orbit_costs()
    orientations()
    assert hodge(201, 48, 48, 432, 432) == 1036224
    assert hodge(129, 24, 24, 216, 432) == 887400
    assert hodge(129, 48, 144, 432, 216) == 344808
