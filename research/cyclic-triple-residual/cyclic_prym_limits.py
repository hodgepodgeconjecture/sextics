"""Fermat character checks for a singular central model. OpenAI Codex assisted."""

from itertools import combinations, product


Z = range(6)
G = (2, 0, 0, 3, 3, 1)
PAIRS = tuple(combinations(Z, 2))
TRIPLES = tuple(I for I in combinations(Z, 3) if 0 in I)
assert len(PAIRS) == 15 and len(TRIPLES) == 10


def active(c, I):
    return sum(c[i] for i in I) % 6 == 0


def exponent(c, I):
    return sum(G[i]*c[i] for i in I) % 6


def multiplier(c, I):
    # 1,zeta_6 coordinates of the sum of the 24 characters.
    roots = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    values = [roots[(r*exponent(c, Z) + (k == 3)*exponent(c, I)) % 6]
              for r in range(6) for k in range(4)]
    a, b = map(sum, zip(*values))
    return a*a + a*b + b*b


def table(d):
    box = [c for c in product(range(1, 6), repeat=6) if sum(c) == d+6]
    invariant = [c for c in box if not exponent(c, Z)]
    protected = [c for c in invariant if c[2] % 3]
    for c in box:
        assert (not exponent(c, Z)) == (
            (c[0]-c[5]) % 3 == 0 and sum(c[3:]) % 2 == 0)
        seen = False
        for I in PAIRS + TRIPLES:
            if active(c, I):
                seen = True
                a = multiplier(c, I)
                assert a in ((0,) if exponent(c, Z) else (144, 252, 468, 576))
        assert seen

    def counts(subset):
        return (len(subset), sum(any(active(c, I) for I in TRIPLES) for c in subset),
                sum(any(active(c, I) for I in PAIRS) for c in subset))

    if d == 6:
        missed = [c for c in protected if not any(active(c, I) for I in TRIPLES)]
        assert {tuple(sorted(c)) for c in missed} == {(1, 1, 1, 2, 2, 5)}
    row = tuple(map(counts, (box, invariant, protected)))
    print(d, *row)
    return row


if __name__ == "__main__":
    assert table(6) == ((426, 316, 380), (80, 64, 66), (67, 51, 54))
    assert table(12) == ((1751, 1190, 1721), (304, 228, 292), (238, 184, 226))
    assert table(18) == ((426, 316, 380), (80, 64, 66), (67, 51, 54))
