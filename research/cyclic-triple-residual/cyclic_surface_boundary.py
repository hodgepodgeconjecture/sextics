"""Exact checks for cyclic-surface-boundary.md on the single-surface witness."""
from collections import defaultdict
from itertools import combinations, product

from cyclic_surface_conics import complement, word
from cyclic_surface_periods import PROTECTED
from cyclic_surface_single import I, K4, K5, MOVES, freq, label, match, neg, source


def only_triples():
    pairs = list(combinations(range(6), 2))
    triples = [h for h in PROTECTED if all(freq(h, P) for P in pairs)]
    assert source in triples and len(triples) == 13
    print("No two-slot activity on", " ".join(map(word, sorted(triples))))


def first(assignment):
    images = {}
    for h, (_, d) in assignment.items():
        if sum(h) == 18:
            h, d = tuple(4-i for i in h), neg(d)
        if sum(h) == 6:
            images[h] = d
    assert set(images) == set(PROTECTED)
    return images


def products(images):
    forms = {d for d in product(range(1, 6), repeat=3) if sum(d) == 6}
    assert len(forms) == 10
    for t, count in ((4, 51), (5, 19)):
        other = 9-t
        pairs = {}
        for h, d in images.items():
            if d[other-4]:
                continue
            a, b = 6-d[2]-d[t], 6-d[3]-d[other]
            assert (a+b) % 6 == d[t-4]
            pairs[h] = ((a, d[2], d[t]), (d[3], b, d[other]))
        assert len(pairs) == len(set(pairs.values())) == count
        assert all({v[i] for v in pairs.values()} == forms for i in (0, 1))
        print("Y", t, "has", count, "product images covering both sets of ten forms.")
        if t == 4:
            assert pairs[source] == ((4, 1, 1), (1, 4, 1))

    # A deck transformation fixing the cycle must fix every nonzero image.
    stabilizer = [g for g in product(range(6), repeat=5)
                  if all(sum(a*b for a, b in zip(g, d[:5])) % 6 == 0
                         for h, d in images.items() if h[2] % 3 == 0)]
    assert stabilizer == [(0,)*5]
    print("Trivial stabilizer among all 7,776 deck transformations.")


# Center, cut, first-layer tests detecting the S and B directions separately.
CASES = [
    ("014", "02", "003003", "100014"),
    ("014", "05", "120111", "100311"),
    ("014", "13", "023100", "300003"),
    ("014", "34", "030300", "003210"),
    ("014", "45", "030003", "010113"),
    ("015", "04", "003003", "010140"),
    ("015", "35", "030300", "010410"),
]


def exceptional(assignment):
    groups = defaultdict(set)
    for h, ((K, P), _) in assignment.items():
        if K == I or len(P) != 2:
            continue
        i, = set(P) & set(K)
        j, = set(P) & set(complement(K))
        assert not freq(h, P)
        x = freq(h, K)
        if (h[i]+1-x) % 6:
            continue
        assert (h[j]+1+x) % 6 == 0 and sum(h) == 12
        groups[K, P].add(h)

    def hits(h, pairs):
        result = []
        for v in pairs:
            step = tuple(b-a for a, b in zip(h, v))
            r = tuple(m.get(step, 0) for m in MOVES)
            if any(r):
                result.append((v, r))
        return result

    centers = set()
    for k, p, u, v in CASES:
        K, P, x, y = map(label, (k, p, u, v))
        assert x in assignment and y in assignment and sum(x) == sum(y) == 6
        assert P == (4, 5) or len(set(P) & set(I)) == 1
        assert (K, P) not in centers
        centers.add((K, P))
        choices = groups[K, P]
        if P == (4, 5):
            assert not groups[K5, P]
        (a, s), = hits(x, choices)
        (b, t), = hits(y, choices)
        assert s == (1, 0) and t in ((0, 1), (0, -1))
        if p == "45":
            assert assignment[x][1][1] == assignment[y][1][1] == 0
            assert a == b == label("043113")
        print(k, p, u, "hits", word(a), s, v, "hits", word(b), t)
    assert len(centers)*36*6 == 1512
    print("Seven sets of 216 exceptional centers.")


if __name__ == "__main__":
    only_triples()
    witness = match()
    products(first(witness))
    exceptional(witness)
