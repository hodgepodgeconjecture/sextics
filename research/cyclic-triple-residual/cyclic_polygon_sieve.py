"""Exact remaining endpoint tests in cyclic-surface-polygons.md."""
from functools import lru_cache
from itertools import permutations, product

import numpy as np

from cyclic_polygon_nodes import FLIPS, SHIFTS
from cyclic_surface_conics import SPLITS, complement, word
from cyclic_surface_grids import ROOTS, label
from cyclic_surface_periods import BOX, EVEN, MOVES, V, weight
from cyclic_surface_polygons import active, norm

KEY = label("010140")
TRIPLE = tuple(map(label, ("223122", "203322", "403344")))
Z = np.array(ROOTS)
ALL = np.array(SHIFTS)
ZERO = SHIFTS[0]


def setup(I, m):
    even = [h for h in EVEN if active(h, I)]
    targets = TRIPLE if m == 4 else (KEY,)
    mask = np.array([active(h, I) for h in targets])
    labels = np.array(even+list(targets))+1
    return labels[:, I[0]], labels[:, complement(I)], len(even), mask


def check(q, n, mask):
    """Last two axes are labels and Eisenstein pairs. Count even-zero rows."""
    ok = ~(q[..., :n, :] != 0).any(axis=(-2, -1))
    v = norm(q[ok][:, n:, :])*mask
    if len(mask) == 1:
        assert not v.any()
    else:
        assert (v[:, 0] >= v[:, 1]+v[:, 2]).all()
    return int(ok.sum())


@lru_cache(None)
def paths(k):
    """Paths of k distinct projective b positions starting at zero, using single flips."""
    if k == 1:
        return ((ZERO,),)
    result = []
    for path in paths(k-1):
        for step in sorted(FLIPS):
            point = tuple((x+y) % 6 for x, y in zip(path[-1], step))
            if point not in path:
                result.append(path+(point,))
    return tuple(result)


def one_path(I, m):
    # At most one non-flip junction. No condition on the closing step.
    x, y, n, mask = setup(I, m)
    a = np.array([(0,)+p for p in permutations(range(1, 6), m-1)])
    b = np.array(paths(m))
    left = Z[a[:, :, None]*x % 6]
    right = b @ y.T % 6
    assert np.isin(right, [0, 3]).all()
    q = np.einsum("aijk,bij->abjk", left+np.roll(left, -1, axis=1), 1-2*(right//3))
    return check(q, n, mask)


def terms(I):
    # All nonzero (4,2) terms for a general S + kappa B. Distinct J monomials.
    J = complement(I)
    rows = sorted({h for move in MOVES for h in move if sum(h[j] for j in I) == 4})
    powers = np.array([h[I[0]]+1 for h in rows])
    right = np.array(rows)[:, J]
    assert len(rows) == len(set(map(tuple, right))) > 0
    assert set(powers) <= {2, 4}
    return powers, right


def intervals(a, powers, right):
    # Both bounding a positions are included. No relative shift has been imposed.
    left = Z[np.array(a)[:, None]*powers % 6]
    pairs = left[:-1]+left[1:]
    for path in paths(len(a)-1):
        b = np.array(path)
        exponents = (b @ right.T+3*np.arange(len(b))[:, None]) % 6
        signs = 1-2*(exponents//3)
        if not (pairs*signs[:, :, None]).sum(axis=0).any():
            yield b


def two_paths(I, m):
    # Opposite bounding a's. Choose the shorter run first, including either in a tie.
    x, y, n, mask = setup(I, m)
    powers, right = terms(I)
    tried = passed = 0
    for k in range(2, m//2+1):
        for p in permutations((1, 2, 4, 5), m-2):
            a = (0,)+p[:k-1]+(3,)+p[k-1:]
            for b, c in product(intervals(a[:k+1], powers, right),
                                intervals(a[k:]+(0,), powers, right)):
                tried += 1
                # Exclude collisions. The junctions at 0 and k are not single flips.
                positions = np.empty((len(ALL), m, 4), dtype=int)
                positions[:, :k] = b
                positions[:, k:] = (c+ALL[:, None, :]) % 6
                keep = np.ones(len(ALL), dtype=bool)
                for i, j in product(range(k), range(k, m)):
                    delta = (positions[:, i]-positions[:, j]) % 6
                    keep &= delta.any(axis=1)
                    if (i, j) in ((0, m-1), (k-1, k)):
                        for step in FLIPS:
                            keep &= (delta != step).any(axis=1)
                positions = positions[keep]
                z = np.array(a)[:, None]*x
                f = positions @ y.T
                q = (Z[(z+f) % 6]+Z[(np.roll(z, -1, axis=0)+f) % 6]).sum(axis=1)
                passed += check(q, n, mask)
    return tried, passed


def split05():
    # The eight lines give at most two nonzero pairs at b positions.
    I = (0, 5)
    x, y, n, mask = setup(I, 4)
    assert mask.tolist() == [True, True, False]
    assert (x[:n+2] == 3).all()
    for p in permutations(range(1, 6), 3):
        a = (-1)**np.array((0,)+p)
        assert np.count_nonzero(a+np.roll(a, -1)) <= 2
    # One pair alone cannot cancel even a single active even label.
    phase = Z[ALL @ y.T % 6]
    for sign in (-1, 1):
        check(Z[0]+sign*phase, n, mask)


def run():
    for h in (KEY,)+TRIPLE:
        assert h in BOX and weight(h) == V
    def splits(h):
        return {word(I) for I in SPLITS if active(h, I)}

    assert splits(KEY) == {"04", "24", "45"}
    assert list(map(splits, TRIPLE)) == [
        {"01", "04", "05", "14", "15", "23", "45"},
        {"04", "05", "45"}, {"01", "14", "15"}]
    assert [len(paths(k)) for k in range(3, 7)] == [12, 36, 72, 144]
    split05()
    stats = {3: [], 4: [], 5: [], 6: []}
    for m in range(3, 7):
        # 23 has only a positive contribution to the triple inequality.
        cases = (splits(TRIPLE[1]) | splits(TRIPLE[2]))-{"05"} if m == 4 else splits(KEY)
        for key in sorted(cases):
            I = label(key)
            terms(I)
            hits = one_path(I, m)
            tried, passed = two_paths(I, m)
            stats[m].append((hits, tried, passed))
            print(2*m, key, "single path even-zero", hits,
                  "paired paths", tried, "even-zero shifts", passed)
    assert stats == {
        3: [(0, 0, 0)]*3,
        4: [(0, 12, 0), (16, 12, 0), (64, 48, 64), (16, 48, 0), (0, 48, 0)],
        5: [(0, 0, 0), (0, 0, 0), (0, 64, 0)],
        6: [(0, 24, 0), (0, 0, 0), (0, 288, 0)],
    }
    print("All key zeros and the three-label inequality verified.")


if __name__ == "__main__":
    run()
