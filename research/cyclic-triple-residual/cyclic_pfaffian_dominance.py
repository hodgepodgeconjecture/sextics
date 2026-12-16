"""Exact dimension and motion tests for graded Pfaffians plus one product.

See cyclic-pfaffian-dominance.md.  A modular rank is used only as a lower
bound on independent universal kernel vectors, never as an upper bound.
"""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, groupby, product
from random import Random
from sys import argv

import numpy as np

GRADES = (2, 0, 0, 3, 3, 1)
P, SEED, CI_SEED = ((65521, 762901, 98341) if "--audit" in argv else (1009, 5139, 219))


@cache
def monomials(d, a, omit=()):
    if d < 0 or d > 6:
        return ()
    indices = [i for i in range(6) if i not in omit]
    return tuple(tuple(m.count(i) for i in range(6))
                 for m in combinations_with_replacement(indices, d)
                 if sum(GRADES[i] for i in m) % 6 == a % 6)


@cache
def partitions(total, low, n):
    if n == 1:
        return ((total,),) if total >= low and (total-low) % 2 == 0 else ()
    return tuple((x,) + rest for x in range(low, total//n + 1, 2)
                 for rest in partitions(total-x, x, n-1))


def row_degrees(n):
    m = n//2
    for low in (n-12, n-11):
        for r in partitions(12, low, n):
            if r[m-1] < 0 or r[m-1]+r[m] < 2:
                continue
            if all(r[i]+r[n-2-i] >= 2 for i in range(m-1)):
                yield r


def row_labels(r):
    """Sort inside degree groups and quotient by simultaneous shift by 3."""
    groups = []
    for _, g in groupby(r):
        n = len(tuple(g))
        groups.append(tuple(combinations_with_replacement(range(6), n)))
    # Strictly smaller in the first group suffices. Retain ties.
    groups[0] = tuple(g for g in groups[0]
                      if g <= tuple(sorted((i+3) % 6 for i in g)))
    m = len(r)//2
    twists = (0,) if r[m-1] == 0 else (0, 3)
    for groups_l in product(*groups):
        l = sum(groups_l, ())
        for b in twists:
            if (sum(l)+b*m) % 6 == 0:
                yield l, b


def products_by_missing():
    candidates = [[] for _ in range(16)]
    for t in range(1, 4):
        for s in range(4 if t == 3 else 6):
            if not monomials(t, s) or not monomials(6-t, -s):
                continue
            allowed = sum(1 << g for g in range(4) if t*g % 6 == s)
            for missing in range(16):
                if not (missing & ~allowed):
                    candidates[missing].append((t, s))
    return candidates


def pure_missing(r, l, b):
    """Use inverse residue counts, then check positivity by sorted pairing."""
    missing = 0
    for g in range(4):
        # Two rows can pair on this axis exactly when these residues add
        # to zero mod 12 and their degree sum is positive.
        groups = [[] for _ in range(12)]
        for x, a in zip(r, l):
            groups[(2*a+b-g*x) % 12].append(x)
        for i in range(7):
            u, v = groups[i], groups[-i]
            if (len(u) != len(v) or (u is v and len(u) % 2)
                    or any(x+y < 2 for x, y in zip(u, reversed(v)))):
                missing |= 1 << g
                break
        if missing in (6, 7) or missing > 10:
            break  # No product covers both grades 1 and 2, or any triple.
    return missing


def matching_edges(n, edges):
    """Union and intersection over all perfect matchings. None if absent."""
    @cache
    def rec(mask):
        if not mask:
            return set(), set()
        i = (mask & -mask).bit_length()-1
        mask ^= 1 << i
        union, forced = set(), None
        for j in range(i+1, n):
            if not (mask >> j & 1) or (i, j) not in edges:
                continue
            child = rec(mask ^ (1 << j))
            if child is None:
                continue
            union.update(child[0])
            union.add((i, j))
            f = child[1] | {(i, j)}
            forced = f if forced is None else forced & f
        return None if forced is None else (union, forced)

    return rec((1 << n)-1)


def spaces(r, l, b, omit=()):
    return {(i, j): ((x+y)//2, (l[i]+l[j]+b) % 6)
            for i, j in combinations(range(len(r)), 2)
            for x, y in [(r[i], r[j])]
            if x+y >= 2 and monomials((x+y)//2, l[i]+l[j]+b, omit)}


def rank(vectors):
    if not vectors:
        return 0
    a = np.array(vectors, dtype=np.int64)
    k = 0
    for j in range(a.shape[1]):
        rows = np.flatnonzero(a[k:, j] % P) + k
        if not len(rows):
            continue
        i = rows[0]
        a[[k, i]] = a[[i, k]]
        pivot = a[k, j:] % P * pow(int(a[k, j]), -1, P) % P
        below = rows[1:]
        a[below, j:] -= a[below, j, None] % P * pivot % P
        k += 1
        if k == len(a):
            break
    return k


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def bounds(r, l, e, t, s, rng):
    """Project the kernel to active matrix entries. Add scaling separately."""
    n = len(r)
    factors = ((t, s), (6-t, -s))
    size = sum(len(monomials(d, a)) for d, a in e.values())
    total = size + sum(len(monomials(d, a)) for d, a in factors)
    idx = {(edge, m): i for i, (edge, m) in enumerate(
        (edge, m) for edge, (d, a) in e.items() for m in monomials(d, a))}
    assert len(idx) == size

    def point(d, a):
        return {m: rng.randrange(1, P) for m in monomials(d, a)}

    coeff = {k: point(*space) for k, space in e.items()}
    vectors = []
    for i in range(n):
        for j in range(n):
            if i == j == 0:
                continue
            for m in monomials((r[i]-r[j])//2, l[i]-l[j]):
                z = np.zeros(size, dtype=np.int64)
                for k in range(n):
                    if k in (i, j):
                        continue
                    dest = min(i, k), max(i, k)
                    src = min(j, k), max(j, k)
                    if dest in e and src in e:
                        sign = 1 if (i < k) == (j < k) else -1
                        for y, c in coeff[src].items():
                            z[idx[dest, add(m, y)]] = sign*c
                if i == j:  # use E_ii - E_00
                    for k in range(1, n):
                        for y, c in coeff.get((0, k), {}).items():
                            z[idx[(0, k), y]] -= c
                vectors.append(z)

    factors_at_point = [point(v, u) for v, u in factors]
    for (v, u), f in zip(factors, factors_at_point):
        for dest, (d, w) in e.items():
            for m in monomials(d-v, w-u):
                z = np.zeros(size, dtype=np.int64)
                for y, c in f.items():
                    z[idx[dest, add(m, y)]] = c
                vectors.append(z)

    projected = rank(vectors)

    @cache
    def pf(mask):
        if not mask:
            return {(0,)*6: 1}
        i = (mask & -mask).bit_length()-1
        mask ^= 1 << i
        result = Counter()
        for j in range(i+1, n):
            if (mask >> j & 1) and (i, j) in coeff:
                sign = (-1)**((mask & ((1 << j)-1)).bit_count())
                for x, a in coeff[i, j].items():
                    for y, c in pf(mask ^ (1 << j)).items():
                        result[add(x, y)] += sign*a*c
        return {k: a % P for k, a in result.items() if a % P}

    row = {m: i for i, m in enumerate(monomials(6, 0))}
    columns = []

    def multiples(f, basis):
        for m in basis:
            z = np.zeros(92, dtype=np.int64)
            for y, c in f.items():
                z[row[add(m, y)]] = c
            columns.append(z)

    for (i, j), (d, a) in e.items():
        # Changing a column sign does not change the rank.
        multiples(pf(((1 << n)-1) ^ (1 << i) ^ (1 << j)), monomials(d, a))
    for i in range(2):
        multiples(factors_at_point[1-i], monomials(*factors[i]))
    assert len(columns) == total
    differential = rank(columns)
    bound = total - projected - 1  # include product scaling
    assert differential <= bound
    return bound, bound - differential


def disconnected(n, union):
    vertices = {0}
    for _ in range(n):
        for edge in union:
            if vertices.intersection(edge):
                vertices.update(edge)
    return len(vertices) < n


def failure(r, l, b, t, s):
    n = len(r)
    for omit in ((0, 5), (0, 1, 2), (3, 4, 5), (0,), (5,)):
        m = matching_edges(n, spaces(r, l, b, omit))
        if m is None:
            return omit
        if len(omit) == 1:
            if disconnected(n, m[0]):
                return omit
        elif m[1] and not (monomials(t, s, omit) and monomials(6-t, -s, omit)):
            return omit
    return None


def run():
    assert len(monomials(6, 0)) == 92
    candidates = products_by_missing()
    assert all(not candidates[i] for i in (6, 7, 11, 12, 13, 14, 15))
    rng = Random(SEED)
    result = []
    for n in (6, 8, 10, 12):
        counts = Counter()
        for r in row_degrees(n):
            counts["degrees"] += 1
            for l, b in row_labels(r):
                counts["labels"] += 1
                for t, s in candidates[pure_missing(r, l, b)]:
                    counts["pure"] += 1
                    fail = failure(r, l, b, t, s)
                    if fail:
                        counts[fail] += 1
                        continue
                    edges = spaces(r, l, b)
                    live, _ = matching_edges(n, edges)
                    e = {k: v for k, v in edges.items() if k in live}
                    bound, gap = bounds(r, l, e, t, s, rng)
                    assert bound < 92, (r, l, b, t, s, bound)
                    if gap >= 2:
                        assert t == 1 and s in (1, 2), (r, l, b, t, s, gap)
                        counts["axis"] += 1
                    else:
                        counts[gap] += 1
        row = tuple(counts[k] for k in ("degrees", "labels", "pure", (0, 5),
                    (0, 1, 2), (3, 4, 5), (0,), (5,), 0, 1, "axis"))
        assert sum(row[3:]) == row[2]
        print(n, *row, flush=True)
        result.append(row)
    return result


def four_products():
    # Check the 4-by-4 case once per unordered multiset of the four pairs.
    types = products_by_missing()[0]
    assert len(types) == 14
    rng = Random(CI_SEED)
    count = Counter()
    for data in combinations_with_replacement(types, 4):
        count["all"] += 1
        if any(2*sum(bool(monomials(d, a, omit) and monomials(6-d, -a, omit))
                     for d, a in data) < 6-k for k in range(6)
               for omit in combinations(range(6), k)):
            continue
        count["pass"] += 1
        if set(data).intersection(((1, 1), (1, 2))):
            continue
        # Each of the first three slots is an edge incident to vertex 0.
        x = sum(d for d, _ in data[:3])-6
        r = (x,) + tuple(2*d-x for d, _ in data[:3])
        y = sum(a for _, a in data[:3])
        b = 3*(y % 2)
        z = ((y-b) % 6)//2
        l = (z,) + tuple((a-z-b) % 6 for _, a in data[:3])
        assert sum(r) == 12 and (sum(l)+2*b) % 6 == 0
        e = spaces(r, l, b)
        assert len(e) == 6 and tuple(e[0, i] for i in (1, 2, 3)) == data[:3]
        _, gap = bounds(r, l, e, *data[3], rng)
        assert gap == 0, (data, gap)
        count["gap_zero"] += 1
    print("four products", dict(count))
    assert (count["all"], count["pass"], count["gap_zero"]) == (2380, 155, 89)


if __name__ == "__main__":
    assert all(P % i for i in range(2, int(P**0.5)+1))
    print("prime", P)
    four_products()
    assert run() == [
        (50, 98666, 3546, 1167, 964, 610, 61, 61, 657, 26, 0),
        (32, 533781, 1870, 364, 537, 463, 51, 51, 394, 6, 4),
        (11, 496762, 276, 46, 82, 82, 0, 0, 66, 0, 0),
        (2, 19222, 46, 0, 2, 2, 0, 0, 42, 0, 0),
    ]
