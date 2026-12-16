"""Check the character assertions of cyclic-pencil-characters.md.

The degree and support arguments are in the note. This replay tests only
finite sets, using the actual polynomial and source of the fixed instance.
"""
from itertools import combinations, product

from small_denominator_bound import (add, add_weight, monomials, polynomial,
                                     source, sub, units, weight, weights)

NAMES = "uvTxyw"
TRIVIAL = (0, 0, 0)
RHO = weight((1,)*6)
CHI = weight(add(source, (1,)*6))
BAR = add_weight(CHI, CHI)


def same_on_kernel(a, b, delta):
    """Are the restrictions to ker(delta) equal?"""
    for _ in range(6):
        if a == b:
            return True
        a = add_weight(a, delta)
    return False


def matches(diff, delta=TRIVIAL):
    c = add_weight(RHO, diff)
    return any(same_on_kernel(c, target, delta) for target in (CHI, BAR))


def diagonal():
    assert RHO == (1, 0, 1) and CHI == (1, 0, 0) and BAR == (2, 0, 0)
    # Pure sixth powers allow one common scale to be removed by fixing v.
    for e in units:
        assert polynomial[tuple(6*i for i in e)] == 7
    assert all(c % 5 == 0 for m, c in polynomial.items() if max(m) < 6)
    actual = set()
    for u, T, x, y, w in product(range(6), repeat=5):
        g = (u, 0, T, x, y, w)
        if all(sum(i*j for i, j in zip(g, m)) % 6 == 0 for m in polynomial):
            actual.add(g)
    predicted = {(2*a, 0, 2*b, 3*c, 3*c, (3*c-2*a) % 6)
                 for a, b, c in weights}
    assert actual == predicted and len(actual) == 18
    assert [g for g in actual if any(g) and all(x % 3 == 0 for x in g)] == [
        (0, 0, 0, 3, 3, 3)]
    print("18 diagonal symmetries, unique involution 3+3. Volume and source:", RHO, CHI)


def smooth_pencils():
    # Two independent generators have at least two distinct monomials.
    for i, j in combinations(units, 2):
        delta = weight(sub(i, j))
        assert any(matches(weight(sub(k, i)), delta) for k in units)
    print("Linear pairs: 15/15.")
    u, v, T, x, y, w = units
    delta = weight(sub(T, u))
    assert all(not same_on_kernel(add_weight(RHO, weight(sub(k, u))), CHI, delta)
               for k in units)
    assert [k for k in units if matches(weight(sub(k, u)), delta)] == [w]

    for d in (2, 3):
        mons = list(monomials(d))
        bad = [m for m in mons if not any(matches(weight(sub(k, m))) for k in mons)]
        assert set(bad) == ({add(T, u), add(T, w)} if d == 2 else set())
        print("Degree", d, "direct replacements:", len(mons)-len(bad), "/", len(mons))
    assert matches(TRIVIAL, weight(sub(u, w)))


def monomial_pencils():
    # The pole index must be in the actual support. Its exponent is
    # allowed to vanish mod 6, so do not infer support from residues.
    for i in (1, 3, 4):
        assert any(matches(weight(sub(j, units[i]))) for j in units)
    total = 0
    for count in (2, 3):
        for support in combinations((0, 2, 5), count):
            deltas = set()
            for r in product(range(6), repeat=count):
                if sum(r) % 6:
                    continue
                p = [0]*6
                for i, k in zip(support, r):
                    p[i] = k
                if weight(p) == TRIVIAL:
                    assert all(k % 3 == 0 for k in p)
                else:
                    deltas.add(weight(p))
            for delta in deltas:
                assert any(matches(weight(sub(j, units[i])), delta)
                           for i in support for j in units)
            total += len(deltas)
            print("Support", "".join(NAMES[i] for i in support),
                  "nonzero characters checked:", len(deltas))
    assert total == 29


if __name__ == "__main__":
    diagonal()
    smooth_pencils()
    monomial_pencils()
