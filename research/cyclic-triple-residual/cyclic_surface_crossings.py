"""Character buckets for two crossing splits and the joint inequality with grids."""
from collections import Counter
from itertools import combinations, product

from cyclic_surface_conics import SPLITS, complement
from cyclic_surface_grids import ROOTS, label, norm, restrict, shifts
from cyclic_surface_periods import BOX, EVEN, V, weight

FOUR = tuple(map(label, ("113331", "113001", "113034", "113304")))
FIVE = tuple(map(label, ("113331", "403221", "023223", "043443", "113421")))


def frequency(h, I):
    k = sum(h[i]+1 for i in I) % 6
    return min(k, 6-k)


def check_crossings():
    sector = [m for m in BOX if weight(m) == V]
    assert len(sector) == 186 and set(FOUR+FIVE) <= set(sector)
    counts = Counter()
    vectors = set()
    for I, K in combinations(SPLITS, 2):
        cells = [set(A) & set(B) for A, B in product((I, complement(I)),
                                                     (K, complement(K)))]
        if not all(cells):
            continue
        assert min(map(len, cells)) == 1 and max(map(len, cells)) <= 3
        counts["splits"] += 1

        def key(h):
            return frequency(h, I), frequency(h, K)

        blocked = set(map(key, EVEN))
        keys = {key(h) for h in sector if 0 in key(h)}-blocked
        if keys:
            counts["used"] += 1
        for pair in keys:
            counts["buckets"] += 1
            vectors.add(tuple(key(h) == pair for h in sector))
            d, *right = [int(key(h) == pair) for h in FOUR]
            assert d >= sum(right)
            a, b, *right = [int(key(h) == pair) for h in FIVE]
            assert a+b >= sum(right)
    assert counts == {"splits": 195, "used": 50, "buckets": 146}
    assert len(vectors) == 132
    assert all(any(col) for col in zip(*vectors))
    print("195 crossing pairs, 50 with unblocked protected labels.")
    print("146 allowed frequency buckets, 132 distinct masks. Both inequalities hold.")


def check_multiplicities():
    # Each of the seven possible frequencies can be selected separately.
    trace = [2, 1, -1, -2, -1, 1]
    for j in (1, 2, 3):
        a = [3+trace[j*t % 6] for t in range(6)]
        assert min(a) > 0 and sum(a) == 18
        for k in range(1, 6):
            phase = [sum(a[t]*ROOTS[k*t % 6][r] for t in range(6)) for r in (0, 1)]
            assert any(phase) == (min(k, 6-k) == j)
    print("Positive integral multiplicities select each nonzero frequency.")


def check_grids():
    tried = passed = 0
    gaps = Counter()
    for I in SPLITS:
        J = complement(I)
        for e, f in product(shifts(I), shifts(J)):
            def value(h):
                if frequency(h, I):
                    return 0
                return norm(restrict(h, I), e)*norm(restrict(h, J), f)

            tried += 1
            if any(map(value, EVEN)):
                continue
            passed += 1
            a, b, *right = map(value, FIVE)
            gap = a+b-sum(right)
            assert gap >= 0
            gaps[gap] += 1
    assert (tried, passed) == (8605, 700)
    assert gaps == {0: 668, 4: 4, 16: 28}
    print("Grid patterns", tried, "passing vanishing", passed, "gaps", dict(gaps))


if __name__ == "__main__":
    check_crossings()
    check_multiplicities()
    check_grids()
