"""Fermat period coordinates and the cylinder kernel. OpenAI Codex assisted."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
import subprocess
import tempfile

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from small_denominator_bound import add, monomials, polynomial, source, weight


def k_weight(m):
    return (2*m[0]+3*m[3]+3*m[4]+m[5]) % 6


def complement(m):
    return tuple(4-x for x in m)


def products(moving, pairs):
    return {complement(s) for c in moving for h in pairs if max(s := add(c, h)) <= 4}


def pair_sums(labels):
    return {h for a, b in combinations_with_replacement(labels, 2)
            if max(h := add(a, b)) <= 4}


def triples(labels):
    return products(labels, pair_sums(labels))


def direct_check(rows, p, first, last):
    # Independently expand G(t)^k/k! at Fermat, without the connection.
    limit = 6
    offset = 1 + len(first) + len(last)
    g = [None] + [{m: q for m, q in zip(first, r[offset:]) if q} for r in rows[:limit]]
    terms = [Counter() for _ in range(limit+1)]
    terms[0][(0,)*6] = 1
    results = [Counter() for _ in terms]
    for k in range(1, limit+1):
        more = [Counter() for _ in terms]
        for n in range(k, limit+1):
            for j in range(1, n-k+2):
                for a, c in terms[n-j].items():
                    for b, d in g[j].items():
                        more[n][add(a, b)] += c*d
            for a, value in more[n].items():
                b = tuple(v % 6 for v in a)
                if 5 in b:
                    continue
                factor = prod(r+1+6*i for r, v in zip(b, a) for i in range(v//6))
                den = factorial(k)*6**sum(v//6 for v in a)
                results[n][b] += value*factor*pow(den, -1, p)
        terms = more
    for n in range(1, limit+1):
        assert [results[n][m] % p for m in first+last] == rows[n-1][1:offset]


def periods(S):
    labels = [m for d in range(0, 25, 6) for m in monomials(d) if weight(m) == (0, 0, 0)]
    first, last = [[m for m in labels if max(m) <= 4 and sum(m) == degree]
                   for degree in (6, 18)]
    assert first == sorted(first) and last == sorted(last)
    assert (len(labels), len(first), len(last)) == (10942, 41, 26)
    g1 = [int(m in S) for m in first]
    assert sum(g1) == 6
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "period"
        source_path = here / "cyclic_prym_period_kernel.cpp"
        subprocess.run(["g++", "-O3", "-std=c++17", source_path, "-o", exe], check=True)
        for p, expected in ((101, 88), (109, 1)):
            for reverse in (0, 1):
                data = [p, len(labels), reverse, *(x for m in labels for x in m), *g1]
                result = subprocess.run([exe], input=" ".join(map(str, data)), text=True,
                                        check=True, capture_output=True)
                rows = [list(map(int, line.split())) for line in result.stdout.splitlines()]
                assert [r[0] for r in rows] == list(range(1, 29))
                assert all(len(r) == 109 and all(0 <= x < p for x in r) for r in rows)
                if not reverse:
                    previous = rows
                else:
                    assert rows == previous
            assert rows[0][1:42] == rows[0][68:] == g1
            assert all(not any(r[1:42]) for r in rows[1:])
            assert all(not any(r[42:68]) for r in rows[:2])
            direct_check(rows, p, first, last)
            det = int(sp.Matrix([r[42:68] for r in rows[2:]]).det(method="domain-ge")) % p
            assert det == expected
            print("Two reductions through 28, direct expansion through 6, determinant", det,
                  "modulo", p, flush=True)
    return {complement(m) for m in last}


def check_closure(S, Q):
    box = [m for m in monomials(6) if max(m) <= 4]
    assert len(box) == 426
    assert Q == {m for m in box if weight(m) == (1, 0, 0)}
    U = {m for m in box if not k_weight(m)}
    R = {m for m in U if m[2] % 3 == 2}
    forced = set()
    for h in pair_sums(Q):
        row = products(S, [h])
        if len(row) == 1:
            forced |= row
    assert len(R) == 15 and forced == R - {(0, 0, 2, 0, 4, 0)}
    found = Q | forced
    counts = [len(found)]
    for _ in range(2):
        found |= triples(found)
        counts.append(len(found))
    assert counts == [40, 74, 82] and found == U
    print("From 26 using the mixed velocity and triples", counts)

    pairs = sorted(pair_sums(U))
    assert len(pairs) == 307
    flags = {m: tuple(i for i, h in enumerate(pairs) if max(add(m, h)) <= 4) for m in box}
    multiplicity = Counter(flags.values())
    assert Counter(multiplicity.values()) == {1: 416, 2: 5}
    edges = {m: {complement(add(m, pairs[i])) for i in flags[m]} for m in box}
    for m in box:
        assert all(m in edges[n] for n in edges[m])
        assert any(multiplicity[flags[n]] == 1 for n in edges[m])
    print("Support signatures", Counter(multiplicity.values()), "all have singleton neighbors")

    components = []
    left = set(box)
    while left:
        queue = [next(iter(left))]
        block = set()
        while queue:
            m = queue.pop()
            if m not in block:
                block.add(m)
                queue.extend(edges[m])
        left -= block
        assert len({min(k_weight(m), (-k_weight(m)) % 6) for m in block}) == 1
        components.append(block)
    assert sorted(map(len, components)) == [80, 82, 128, 136]
    assert Counter(map(k_weight, box)) == dict(enumerate([82, 64, 68, 80, 68, 64]))
    survivors = []
    for bits in product(range(2), repeat=len(components)):
        family = set().union(*(block for bit, block in zip(bits, components) if bit))
        if U <= family and triples(family) <= family:
            survivors.append(tuple(sorted(set(map(k_weight, family)))))
    assert set(survivors) == {(0,), (0, 3), (0, 2, 4), tuple(range(6))}
    print("Possible sets of weights", sorted(survivors))

    odd = [m for m in box if k_weight(m) % 2]
    assert len(odd) == 208 and k_weight(source) == 3
    assert all(k_weight(m) == 3 for m in box if weight(m) in ((0, 0, 1), (1, 0, 1)))
    assert len({tuple(m[j] for m in odd) for j in range(6)}) == 6
    character = sp.Matrix([[x+1 for x in m] for m in odd])
    smith = smith_normal_form(character, domain=sp.ZZ)
    assert list(map(abs, smith.diagonal())) == [1, 1, 1, 1, 2, 12]
    print("208 odd labels distinguish the axes, character Smith factors 1 1 1 1 2 12")


if __name__ == "__main__":
    diagonal = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    mixed = {m for m in polynomial if max(m) < 6}
    assert polynomial == {**diagonal, **dict.fromkeys(mixed, 5)}
    check_closure(mixed, periods(mixed))
