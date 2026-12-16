"""All-degree coefficient-motion count on the resolved order-three quotient.

Run with assertions enabled. All numbers are integers. See the generating
series and the proof of the degree bounds in cyclic-crepant-sections.md.
"""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product

BITS = (0, 1)
PAIRS = tuple(product(BITS, repeat=2))
LIMIT = 120


def prepare(deck, kind):
    """Coefficients of the denominator expansion including 1-t^6."""
    mod = 6 if deck else 2
    # First factor (1-t^6)/(1-t) corresponds to the v-exponent below six.
    f = Counter({(i, 0): 1 for i in range(6)})
    extra = (((1, 0), (1, 3)), ((1, 0), (3, 3)), ((3, 0), (1, 3)))
    for step, h in ((1, 4), (1, 3), (1, 3)) + extra[kind]:
        for i in range(step, LIMIT+1):
            for j in range(mod):
                f[i, j] += f[i-step, (j-h) % mod]
    return f


TABLE = {(deck, kind): prepare(deck, kind)
         for deck in BITS for kind in range(3)}


def f(n, j, deck, kind):
    assert n <= LIMIT
    if kind:
        n -= 1
    if kind == 2:
        j -= 3
    return TABLE[deck, kind][n, j % (6 if deck else 2)]


def G(u, v, i, j, deck, kind):
    def h(n, p):
        return f(n, p, deck, kind)

    i, j = 3*i, 3*j
    return (h(u, i)+h(v, j)-h(v-u, j-i)
            + sum(h(u, i+l)+h(v, j+l)-h(u+v, i+j+l)
                  for l in ((3, 1) if deck else (3,))))


def leading(u, v, deck):
    return ((1+deck)*(u+v)**4+(v-u)**4-(2+deck)*(u**4+v**4))*(1 if deck else 3)


def error(u, v, deck, kind):
    return 24*(1+u+v)*((1+u*v*deck) if kind else 5)


def differences(rows):
    out = []
    for row in rows:
        r = []
        while row:
            r.append(row[0])
            row = [y-x for x, y in zip(row, row[1:])]
        out.append(r)
    return list(zip(*out))


def positive(fn, univariate=False):
    rows = [[fn(i, j) for j in range(1 if univariate else 5)] for i in range(5)]
    delta = differences(differences(rows))
    assert all(c >= 0 for row in delta for c in row), delta


def estimates(deck):
    # A univariate slice for u=v avoids extending f(0) by interpolation.
    count = 0
    for kind in range(3):
        for i, j in PAIRS:
            def test(u, v):
                h = 24*G(u, v, i, j, deck, kind)
                e = error(u, v, deck, kind)
                r = leading(u, v, deck)
                return 3*(e+h)+r if kind else e-h-r

            lo = 0 if kind else 1
            for x in range(lo, lo+6):
                positive(lambda m, n: test(x+6*m, x+6*m), univariate=True)
                count += 1
                for y in range(1, 7):
                    positive(lambda m, n: test(x+6*m, x+6*m+y+6*n))
                    count += 1
                    if kind:
                        positive(lambda m, n: test(x+6*m+y+6*n, x+6*m))
                        count += 1
    assert count == 792

    def gap(u, v):
        return leading(u, v, deck)-3*sum(error(u, v, deck, r) for r in range(3))+144

    positive(lambda m, n: gap(12+m, 12+m+n))
    positive(lambda m, n: gap(1+m, 37+m+n))
    print("deck", deck, "verified", count, "polynomial estimates and two tails")


def finite_quotient(deck):
    @cache
    def corner(u, v, r):
        z = max(-G(u, v, i, j, deck, r) for i, j in PAIRS)
        if u:
            z = max(z, corner(u-1, v, r))
        if v:
            z = max(z, corner(u, v-1, r))
        return z

    exceptions = []
    for u in range(1, 12):
        for v in range(u, u+36):
            upper = (max(G(u, v, i, j, deck, 0) for i, j in PAIRS)
                     + corner(u, v, 1) + corner(u, v, 2) - 2)
            if upper > 0:
                exceptions.append((u, v, upper))
    assert exceptions == [(1, 1, 2)]
    print("deck", deck, "coarse exceptions", exceptions)


@cache
def direct(q, a, b, p, deck):
    """Count normal-form monomials directly, also for differences."""
    d = q+a+b
    I, J = a+2*b, 2*a+b
    count = 0
    for i in range(d+1):
        for j in range(d-i+1):
            if (i+2*j-I) % 3 or i+2*j < I or 2*i+j < J:
                continue
            for t in range(d-i-j+1):
                for v in range(min(6, d-i-j-t+1)):
                    s = d-i-j-t-v
                    if (3*(s+j)+4*t-p) % (6 if deck else 2) == 0:
                        count += s+1
    return count


def small(deck):
    for q in range(6):
        for a, b, p in product(range(q+1), range(q+1), range(6)):
            assert direct(q, a, b, p, deck) == (
                f(q, p-3*b, deck, 0)-f(q-a, p-3*b, deck, 1)-f(q-b, p, deck, 2))
    data = [(a, b, 3*i) for a, b, i in product(BITS, repeat=3)
            if direct(1, a, b, 3*i, deck) >= 2]
    out = []
    for (a, b, p), (x, y, w) in combinations_with_replacement(data, 2):
        n1 = direct(1, a, b, p, deck)-1-direct(0, a-x, b-y, p-w, deck)
        n2 = direct(1, x, y, w, deck)-1-direct(0, x-a, y-b, w-p, deck)
        if min(n1, n2) <= 0:
            continue
        c = sum(direct(2, a+x, b+y, p+w+l, deck)
                - direct(1, a, b, p+l, deck) - direct(1, x, y, w+l, deck)
                for l in ((3, 1) if deck else (3,)))
        out.append(n1+n2-c)
    assert max(out) == -deck
    print("deck", deck, "maximum for (1,1)", max(out))


if __name__ == "__main__":
    for keep_deck in BITS:
        estimates(keep_deck)
        finite_quotient(keep_deck)
        small(keep_deck)
