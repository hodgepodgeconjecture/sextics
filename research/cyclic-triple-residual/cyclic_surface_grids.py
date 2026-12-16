"""Exact first-layer tests for cyclic-surface-grids.md. No optimizer needed."""
from collections import Counter
from itertools import product

from cyclic_surface_conics import SPLITS, complement, active, word
from cyclic_surface_periods import PROTECTED, EVEN, V, weight, source, MOVES


def label(s):
    return tuple(map(int, s))


A, B, C = map(label, ("010113", "010023", "010140"))
NORMS = (4, 3, 1, 0, 1, 3)  # |1+zeta^k|^2
ROOTS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def restrict(m, I):
    return tuple(m[i] for i in I)


def shifts(I):
    for e in product(range(6), repeat=len(I)-1):
        if any(e) and e <= tuple(-x % 6 for x in e):
            yield e+(0,)


def norm(m, e):
    assert len(m) == len(e)
    return NORMS[sum((x+1)*y for x, y in zip(m, e)) % 6]


def grids():
    orig = {m for m in PROTECTED if weight(m) == V}
    assert len(orig) == 41 and {A, B, C, source} <= orig
    stats = {k: Counter() for k in (2, 3)}
    triples, vectors, example = set(), set(), {}
    for I in SPLITS:
        J = complement(I)
        sets = [list(shifts(K)) for K in (I, J)]
        even = [m for m in EVEN if active(m, I)]
        odd = [m for m in PROTECTED if active(m, I)]
        for e, f in product(*sets):
            def value(m):
                return norm(restrict(m, I), e)*norm(restrict(m, J), f)

            stats[len(I)]["tested"] += 1
            if any(value(m) for m in even):
                continue
            act = {m: value(m) for m in odd if value(m)}
            if not act:
                continue
            stats[len(I)]["pass"] += 1
            for m in act:
                stats[len(I)][m] += 1
                example.setdefault(m, (I, e, f, act[m]))
            vectors.add(tuple(act.get(m, 0) for m in PROTECTED))
            a, b, c = (act.get(m, 0) for m in (A, B, C))
            assert 3*(a-b) >= c
            triples.add((a, b, c))
    assert len(vectors) == 395 and set(example) == set(PROTECTED)
    assert triples == {(0, 0, 0), (4, 0, 0), (4, 0, 4), (4, 0, 12),
                       (4, 4, 0), (16, 0, 0), (16, 16, 0)}
    for k, counts in stats.items():
        n = sum(counts[m] > 0 for m in orig)
        d = sum(counts[m] > 0 for m in PROTECTED if m not in orig)
        print(k, 6-k, "tested", counts["tested"], "pass", counts["pass"],
              "original", n, "dual", d)
        assert (n, d) == {2: (27, 19), 3: (32, 18)}[k]
    print("label  #2+4  #3+3  witness I e f   squared multiplier")
    for m in sorted(orig):
        I, e, f, q = example[m]
        print(word(m), stats[2][m], stats[3][m], word(I), word(e), word(f), q)
    print("All 67 covered, including the 41 above. Triples", sorted(triples))


def mixed_endpoints():
    # The cases used for arbitrary endpoint correspondences.
    masks = {word(I): tuple(word(m) for m in (A, B, C) if active(m, I))
             for I in SPLITS if any(active(m, I) for m in (A, B, C))}
    a, b, c = map(word, (A, B, C))
    assert masks == {"04": (c,), "15": (a, b), "24": (c,), "35": (a,),
                     "45": (a, c), "014": (b,), "025": (a, b), "035": (b,)}

    def rows(I):
        return {(word(restrict(m, I)), word(restrict(m, complement(I))))
                for m in EVEN if active(m, I)}

    for s, i in (("04", "31"), ("24", "13")):
        I = label(s)
        assert (i, word(restrict(C, complement(I)))) in rows(I)
        assert all(norm(label(i), (k, 0)) for k in range(6))
    I = label("15")
    assert {("40", "0011"), ("40", "0002")} <= rows(I)
    assert all(norm(label("40"), (k, 0)) for k in range(6) if k != 3)
    assert {("13", "0101"), ("13", "0110"),
            ("31", "1001"), ("31", "1010")} <= rows(I)
    assert all(norm(label(i), (3, 0)) == 4 for i in ("13", "31"))
    assert [restrict(m, I) for m in (A, B)] == [label("13")]*2
    assert [word(restrict(m, complement(I))) for m in (A, B)] == ["0011", "0002"]
    I = label("45")
    assert restrict(A, complement(I)) == restrict(C, complement(I))
    for k in range(6):
        assert norm(restrict(C, I), (k, 0)) <= 3*norm(restrict(A, I), (k, 0))

    for s, ilist, jlist in (("014", ("003", "021"), ("120", "300")),
                            ("025", ("030", "300"), ("003", "012")),
                            ("035", (), ("003", "111", "201"))):
        I = label(s)
        i = word(restrict(B, I))
        j = word(restrict(B, complement(I)))
        assert {(i, d) for d in jlist} | {(d, j) for d in ilist} <= rows(I)
        if s == "025":
            assert restrict(A, I) == restrict(B, I)
            assert (word(restrict(A, complement(I))), j) == ("111", "102")
        if s == "035":
            assert all(any(norm(label(d), e) for d in jlist) for e in shifts(I))
    print("Endpoint rows and phase bounds for all eight relevant splits verified.")


def ordinary():
    _, D = MOVES
    pure = (0, 1, 2)
    for I in SPLITS:
        J = complement(I)
        terms = Counter(restrict(m, J) for m in D if sum(restrict(m, I)) == 3)
        if I == pure:
            assert not terms
        else:
            assert 1 in terms.values()
    rows = [m for m in D if sum(m[:3]) == 4]
    tests = [label("130101"), label("013200")]
    for m in tests:
        assert [n for n in rows if n[3:] == m[3:]] == [m]

    def compatible(e, m):
        k = sum(i*j for i, j in zip(e, m[:3]))
        return len({tuple(a-b for a, b in zip(ROOTS[(k+x) % 6], ROOTS[-x]))
                    for x in e}) == 1

    assert not any(all(compatible(e, m) for m in tests) for e in shifts(pure))
    print("Every diagonal grid fails the ordinary B direction.")


if __name__ == "__main__":
    grids()
    mixed_endpoints()
    ordinary()
