"""Exact positive scalar on the Fermat member. See cyclic-surface-polygons.md."""
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sp

from cyclic_surface_conics import SPLITS, complement, word
from cyclic_surface_grids import ROOTS, label
from cyclic_surface_periods import BOX, V, OMEGA, weight, source


def active(m, I):
    """The criterion for all three layers uses characters, modulo six."""
    return sum(m[i]+1 for i in I) % 6 == 0


def norm(pair):
    a, b = np.moveaxis(pair, -1, 0)
    return a*a+a*b+b*b


def endpoints(K, first, second):
    assert len(first) == len(second) == len(K)
    assert first[-1] == second[-1] == 0 and max(first+second) < 6
    v = np.array([(0,)*len(K), first, second], dtype=np.int64)
    flip = np.array([3*int(i >= 3) for i in K])
    pts = np.vstack((v, v+flip)) % 6
    assert len(set(map(tuple, (pts-pts[:, -1:]) % 6))) == 6
    return pts


def traces(labels, I, a, b):
    """Sum the twelve phases before squaring. Use all six first points for 2+4."""
    J = complement(I)
    c = np.array(labels)+1
    x = a @ c[:, I].T
    y = b @ c[:, J].T
    phase = np.vstack((x+y, np.roll(x, -1, axis=0)+y)) % 6
    sums = np.array(ROOTS)[phase].sum(axis=0)
    return norm(sums)*np.array([active(m, I) for m in labels])


def audit(patterns, coeff, den):
    # Rebuild both permutations and the conjugate sectors without reindexing rows.
    # The norm is an integer <= 144 for a single polygon, so its value modulo
    # 1009 is exact. Use the pairing of a phase with its inverse.
    from itertools import product

    p = 1009
    roots = np.array([pow(375, i, p) for i in range(6)])
    assert len(set(roots)) == 6 and roots[3] == p-1
    C = np.array([c for c in product(range(1, 6), repeat=6)
                  if sum(c) % 6 == 0 and c[2] % 3 and (c[0]-c[5]) % 3 == 0])
    assert len(C) == 748
    cols = []
    for I, a1, b1, a2, b2 in patterns:
        pts = np.zeros((6, 6), dtype=int)
        pts[1:3, I] = [a1, a2]
        pts[1:3, complement(I)] = [b1, b2]
        pts[3:] = pts[:3]
        pts[3:, 3:] += 3
        s = np.array([int(i in I) for i in range(6)])
        lines = np.vstack((pts, (1-s)*pts+s*np.roll(pts, -1, axis=0)))
        total = np.zeros(len(C), dtype=int)
        for perm in ([0, 1, 2, 3, 4, 5], [0, 1, 2, 4, 3, 5]):
            e = C @ lines[:, perm].T
            v = (roots[e % 6].sum(axis=1)*roots[-e % 6].sum(axis=1)) % p
            assert max(v) <= 144
            total += v*((C @ s[perm]) % 6 == 0)
        cols.append(total)
    protected = (C[:, 3:].sum(axis=1) % 2 == 0).astype(int)
    assert protected.sum() == 372
    assert sp.Matrix(np.array(cols).T.tolist())*coeff == den*sp.Matrix(protected.tolist())
    print("Separate phase check passed on all 372 protected and 376 vanishing labels.")


def positive():
    sector = [m for m in BOX if weight(m) == V]
    vanish = [m for m in BOX if weight(m) == OMEGA]
    assert len(sector) == 186 and len(vanish) == 188 and source in sector
    assert Counter(map(sum, sector)) == {6: 41, 12: 119, 18: 26}
    swap = [sector.index(m[:3]+(m[4], m[3], m[5])) for m in sector]
    rows = [i for i, j in enumerate(swap) if i <= j]
    assert len(rows) == 110

    path = Path(__file__).with_name("cyclic-polygon-patterns.txt")
    columns, sizes = [], Counter()
    patterns = [tuple(map(label, line.split())) for line in path.read_text().splitlines()]
    for I, a1, b1, a2, b2 in patterns:
        assert I in SPLITS
        a = endpoints(I, a1, a2)
        b = endpoints(complement(I), b1, b2)
        sizes[len(I)] += 1
        assert not traces(vanish, I, a, b).any()
        v = traces(sector, I, a, b)
        assert v.any()
        columns.append(v+v[swap])
    assert sizes == {2: 56, 3: 54}

    # solve_den uses exact integer arithmetic. Verify all rows before reporting.
    M = sp.Matrix(np.array(columns).T.tolist())
    A = M[rows, :]
    assert A.shape == (110, 110)
    numerators, den = A.to_DM().solve_den(sp.ones(110, 1).to_DM())
    coeff = numerators.to_Matrix()
    if den < 0:
        coeff, den = -coeff, -den
    common = sp.gcd_list([den, *coeff])
    coeff, den = coeff/common, den//common
    assert all(k.is_Integer and k > 0 for k in coeff) and den > 0
    assert M*coeff == den*sp.ones(186, 1)
    print("110 patterns and their swaps, all 188 vanishing tests passed.")
    print("Positive equal totals on 41 + 119 + 26, including", word(source))
    print("Common total before the factor 6:", den)
    audit(patterns, coeff, den)
    return coeff, den


if __name__ == "__main__":
    positive()
