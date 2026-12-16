"""Companion checks for the single-support argument on the fixed sextic.

Run with Python 3.10+, PyYAML, NumPy and SymPy from the repository root.
The default comparisons use integer arithmetic and rational elimination.
Prepared with OpenAI Codex assistance.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, prod

from small_denominator_bound import (
    add, gradient, jacobian_columns, monomials, polynomial, sub, units, weight,
)


def pairs():
    def label(a):
        h = weight(tuple(i+1 for i in a))
        return min(h, tuple(-x % n for x, n in zip(h, (3, 3, 2))))
    c = Counter(label(a) for a in monomials(6) if max(a) <= 4)
    assert c[1, 0, 0] == c[1, 0, 1] == 67
    assert sorted(c.values()) == [13, 15, 19, 23, 54, 55, 56, 57, 67, 67]
    print("Rational character pieces in (3,1)", sorted(c.items()))


def central():
    """Compute the central coefficient of (7F)^120 directly over Z."""
    n = 120
    f = [factorial(j) for j in range(n+1)]
    # A, B, C, D, E, G count the six mixed monomials in this order.
    assert sorted(m for m, c in polynomial.items() if c == 5)[::-1] == [
        (3, 1, 0, 1, 1, 0), (3, 0, 3, 0, 0, 0), (2, 0, 0, 1, 1, 2),
        (1, 1, 0, 0, 3, 1), (1, 0, 3, 0, 1, 1), (0, 1, 3, 1, 1, 0)]
    assert {m for m, c in polynomial.items() if c == 7} == {
        tuple(6*i for i in u) for u in units}
    assert len(polynomial) == 12
    terms = total = 0
    for D in range(n//3+1):
        for C in range(D % 6, min(n-3*D, (n-D)//2)+1, 6):
            for E in range(-3*D % 6, min(n//3, n-3*D-C, n-2*C-D)+1, 6):
                w = (n-2*C-D-E)//6
                limit = (n-2*C-D-E)//3
                for G in range(min(n//3-E, n-3*D-C-E)+1):
                    for A in range((-D-G) % 6, min(n-C-3*D-E-G, limit)+1, 6):
                        v = (n-A-D-G)//6
                        x = (n-A-C-G)//6
                        y = (n-A-C-3*D-E-G)//6
                        for B in range(A % 2, min(n//3-E-G, limit-A)+1, 2):
                            u = (n-3*A-3*B-2*C-D-E)//6
                            t = (n-3*(B+E+G))//6
                            counts = (u, v, t, x, y, w, A, B, C, D, E, G)
                            assert min(counts) >= 0 and sum(counts) == n
                            a = u+v+t+x+y+w
                            total += f[n]//prod(f[i] for i in counts)*7**a*5**(n-a)
                            terms += 1
    assert terms == 423596 and total % 121 == 55
    print("Central multinomials", terms, "coefficient mod 121", total % 121)
    return total//11 % 11


def two_steps():
    """Independent mod 11 calculation through the first filtered quotient."""
    p = 11
    mixed = [e for e in polynomial if max(e) < 6]
    fixed = [[i for i in range(6) if all(e[i] == 0 for e in mixed[j:])]
             for j in range(len(mixed)+1)]
    factors = {a: [pow(a, k, p)*pow(factorial(k), -1, p) % p for k in range(p)]
               for a in (5, 7)}

    def expand(j, v):
        if any(v[i] % 6 for i in fixed[j]):
            return 0
        if j == len(mixed):
            assert max(v) < 6*p
            return prod(factors[7][x//6] for x in v) % p
        m = mixed[j]
        bound = min(b//a for a, b in zip(m, v) if a)
        s = 0
        for k in range(min(bound, p-1)+1):
            s += factors[5][k]*expand(j+1, tuple(b-k*a for a, b in zip(m, v)))
        return s % p

    labels = [a for a in monomials(6) if weight(a) == (1, 0, 0)]
    c = [factorial(p-2)*expand(0, tuple(p-1-x for x in a)) % p for a in labels]
    d = [-(factorial(2*p-1)//p)*expand(0, tuple(p*(x+1)-1 for x in a)) % p
         for a in labels]
    constraints = jacobian_columns(6, (1, 0, 0))
    assert len(labels) == 27 and len(constraints) == 1
    assert all(sum(h.get(a, 0)*x for a, x in zip(labels, c)) % p == 0
               for h in constraints)
    value = sum(x*y for x, y in zip(c, d)) % p
    print("Two Frobenius steps through", len(labels), "coordinates give", value)
    return value


def rational_rank(rows):
    basis = {}
    for row in rows:
        q = {i: Fraction(a) for i, a in row.items()}
        while q:
            k = min(q)
            z = q.pop(k)
            if k not in basis:
                basis[k] = {i: a/z for i, a in q.items()}
                break
            for i, a in basis[k].items():
                t = q.get(i, 0)-z*a
                if t:
                    q[i] = t
                else:
                    q.pop(i, None)
    return len(basis)


def jacobian_test():
    killed = {m for m in monomials(6) if weight(m) in ((0, 0, 1), (1, 0, 1))}
    assert len(killed) == 73 and sum(max(m) <= 4 for m in killed) == 67
    labels = [m for m in killed if max(m) <= 4]
    survivors = [a for a in product(range(5), repeat=6) if sum(a) <= 12 and
                 all(max(add(a, m)) > 4 for m in labels)]
    assert survivors == [(0, 0, 0, 4, 4, 4), (4, 4, 4, 0, 0, 0)]
    print("Common kernel through degree 12 at five", survivors)
    # Keep only monomials not divisible by any of the 73 degree-six generators.
    left = set(monomials(6))-killed
    for d in range(7, 14):
        candidates = {add(e, a) for e in units for a in left}
        left = {a for a in candidates if all(
            sub(a, e) in left for j, e in enumerate(units) if a[j])}
        if d < 12:
            continue
        blocks = defaultdict(list)
        for a in sorted(left):
            blocks[weight(a)].append(a)
        defects = {}
        for h, block in blocks.items():
            rows = defaultdict(dict)
            for j, a in enumerate(block):
                for i, f in enumerate(gradient):
                    for m, n in f.items():
                        b = sub(a, m)
                        if min(b) >= 0:
                            rows[i, b][j] = n
            missing = len(block)-rational_rank(rows.values())
            if missing:
                defects[h] = missing
        assert (len(left), defects) == {
            12: (344, {(0, 2, 0): 1, (1, 1, 0): 1}), 13: (381, {})}[d]
        print("Degree", d, "survivors", len(left), "quotient over Q", defects)


if __name__ == "__main__":
    pairs()
    assert central() == two_steps() == 5
    jacobian_test()
