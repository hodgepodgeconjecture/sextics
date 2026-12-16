"""Factor tests on Fermat elliptic curves. Prepared with OpenAI Codex assistance."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import sympy as sp

from small_denominator_bound import weight


indices = range(6)
box = [m for m in product(range(5), repeat=6) if sum(m) == 6]
W = [m for m in box if weight(m) == (0, 0, 0)]
V = [m for m in box if weight(m) in [(0, 0, 1), (1, 0, 1)]]


def pairs():
    # A singleton denotes a sign, a pair a swap, and (i,j,i) the
    # two commuting swaps on the same coordinates acting with opposite signs.
    for i, j in combinations(indices, 2):
        yield ((i,), (j,))
        yield ((i, j, i),)
    for i in indices:
        for j, k in combinations(sorted(set(indices)-{i}), 2):
            yield ((i,), (j, k))
    for b, c in combinations(combinations(indices, 2), 2):
        if not set(b).intersection(c):
            yield (b, c)


def factors(blocks, m):
    # Return None for zero, otherwise the multiset of remaining linear forms.
    # A triple (i,j,r) stands for z_i - exp(2 pi i r) z_j.
    terms = []
    for block in blocks:
        i = block[0]
        if len(block) == 1:
            if m[i] % 2 == 0:
                return None
            terms += [i]*(m[i]-1)
            continue
        j = block[1]
        e = abs(m[i]-m[j])
        both = len(block) == 3
        if not e or (both and e % 2):
            return None
        terms += [i, j]*min(m[i], m[j])
        terms += [(i, j, Fraction(r, e)) for r in range(1, e) if not (both and 2*r == e)]
    for i in set(indices) - set(sum(blocks, ())):
        terms += [i]*m[i]
    assert len(terms) == 4
    return Counter(terms)


def verify_factor_rule():
    x, y = sp.symbols("x y")
    for e in range(1, 5):
        for both in (False, True):
            if both and e % 2:
                continue
            c = 2 if both else 1
            factors_left = [r for r in range(1, e) if not (both and 2*r == e)]
            poly = sum(x**(e-c-j)*y**j for j in range(0, e, c))
            assert sp.expand(poly*(x**c-y**c)) == x**e-y**e
            assert len(factors_left) == e-c
    a, b = sp.symbols("a b")
    assert sp.expand(((a+b)**3-(a-b)**3)/2) == 3*a**2*b+b**3


def main():
    verify_factor_rule()
    assert len(W) == 41 and len(V) == 67
    # Reflections of order three: a surviving W numerator with exponent two.
    counts = [sum(m[i] == 2 for m in W) for i in indices]
    assert counts == [4, 8, 0, 8, 8, 4] and all(m[2] != 2 for m in V)
    print("Order-three counts", counts)
    table = Counter()
    last = []
    invisible = []
    for blocks in pairs():
        kind = tuple(map(len, blocks))
        if not any(factors(blocks, m) for m in V):
            invisible.append(blocks)
            continue
        forms = [factors(blocks, m) for m in W]
        forms = [f for f in forms if f is not None]
        if any(x != y and (x & y) for x, y in combinations(forms, 2)):
            table[kind] += 1
        else:
            last.append(blocks)
    assert table == {(1, 1): 15, (1, 2): 59, (2, 2): 45, (3,): 14}
    assert invisible == [((0, 5, 0),)]
    assert last == [((2,), (0, 5))]
    # Also use the quartic from the T derivative of the sextic.
    mixed = factors(last[0], (3, 0, 3, 0, 0, 0))
    pure = Counter([2]*4)
    assert mixed != pure and mixed & pure
    print("Shared factor tests", table, "plus T sign and uw swap")
    print("Both swaps on uw have zero protected projection")


if __name__ == "__main__":
    main()
