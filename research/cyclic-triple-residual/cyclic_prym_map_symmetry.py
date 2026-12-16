"""Uncorrected Fermat volume and symmetries of a possible image. OpenAI Codex assisted."""

from itertools import combinations, permutations
from math import comb, prod

import numpy as np
from flint import nmod_mat

from small_denominator_bound import monomials, polynomial, source, weight


def periods(S, p):
    # Enumerate the six multinomial counts of sum at most N, split as two triples.
    N = 41
    triple = [np.array(list(monomials(j, 3)), dtype=np.int64) for j in range(N+1)]
    inv = [1]
    for j in range(1, N+1):
        inv.append(inv[-1]*pow(j, -1, p) % p)
    inv = np.array(inv)
    red = [1, 1, 1, 1, 1, 0]
    for j in range(6, 6*N+1):
        red.append(red[j-6]*(j-5)*pow(6, -1, p) % p)
    red = np.array(red)
    # Encoded residues are in [0, 6^6). Column product < 109^6 and the
    # final unreduced sums use at most binom(47,6) terms of size < 109.
    radix = 6**np.arange(6)
    result = np.zeros((N+1, 6**6), dtype=np.int64)
    seen = 0
    for j, left in enumerate(triple):
        right = np.vstack(triple[:N-j+1])
        la, rb = left @ S[:3], right @ S[3:]
        a = (la[:, None, :] + rb[None, :, :]).reshape(-1, 6)
        order = np.tile(j+right.sum(axis=1), len(left))
        factor = np.outer(inv[left].prod(axis=1), inv[right].prod(axis=1)).ravel() % p
        value = (red[a].prod(axis=1) % p)*factor % p
        np.add.at(result, (order, (a % 6) @ radix), value)
        seen += len(a)
    assert seen == comb(47, 6)
    result %= p
    # Check the low orders by multiplying S without a multinomial table.
    term = {(0,)*6: 1}
    for n in range(5):
        check = np.zeros(6**6, dtype=np.int64)
        new = {}
        for m, count in term.items():
            j = sum((x % 6)*6**i for i, x in enumerate(m))
            c = prod(prod(range((x % 6)+1, x, 6)) for x in m)
            if all(x % 6 != 5 for x in m):
                check[j] += count*inv[n]*c*pow(6, -sum(x//6 for x in m), p) % p
            for e in S:
                v = tuple(int(x)+int(y) for x, y in zip(m, e))
                new[v] = new.get(v, 0) + count
        assert np.array_equal(result[n], check % p)
        term = new
    dets = []
    for degree, first, size in ((6, 1, 41), (18, 3, 26)):
        labels = [m for m in monomials(degree) if max(m) <= 4 and weight(m) == (0, 0, 0)]
        assert len(labels) == size
        data = result[first:first+size, np.array(labels) @ radix]
        dets.append(int(nmod_mat(data.tolist(), p).det()))
    print("Volume determinants", p, *dets)
    return tuple(dets)


def symmetry(labels):
    V = {m for m in labels if weight(m) in ((0, 0, 1), (1, 0, 1))}
    W = [m for m in labels if weight(m) in ((0, 0, 0), (1, 0, 0))]
    assert len(V) == len(W) == 67
    axes = set(range(6))
    total = 0
    for g in permutations(range(6)):
        disjoint = not any(tuple(m[i] for i in g) in V for m in W)
        assert disjoint == (set(g[:3]) in ({0, 1, 2}, {3, 4, 5}))
        total += disjoint
    assert total == 72
    print("Permutations preserving the necessary disjointness", total, "of 720")

    # Central root-of-unity stabilizer for families ruled by rational curves.
    # Products lambda^(m+1) must be 1 for every protected label.
    characters = np.array(sorted(V))+1
    group = np.indices((6,)*5).reshape(5, -1)
    keep = group[:, np.all((characters[:, 1:] @ group) % 6 == 0, axis=0)]
    k = np.array([4, 4, 1, 1, 5])
    assert {tuple(row) for row in keep.T} == {tuple(i*k % 6) for i in range(6)}
    assert all(any(m[a] != m[b] for m in V) for a, b in combinations(range(6), 2))
    print("Diagonal kernel with u fixed", keep.T.tolist())
    same, cross = 0, 0
    for a, b in combinations(range(6), 2):
        for c, e in permutations(sorted(axes-{a, b}), 2):
            if (a < 3) != (b < 3):
                cross += 1
                continue
            found = [m for m in V if m[a] != m[b] and (m[a]-m[b]) % 2 == 0
                     and (m[a]+m[c]+m[e]+1) % 2 == 1]
            assert found
            same += 1
    assert (cross, same) == (108, 72)
    print("Four-quadric assignments", cross, "by permutation,", same, "by character")


def main():
    assert source == (3, 0, 0, 3, 0, 0)
    S = sorted(e for e in polynomial if max(e) <= 4)
    assert len(S) == 6 and all(polynomial[e] == 5 and weight(e) == (0, 0, 0) for e in S)
    for p, expected in ((101, (29, 43)), (109, (66, 106))):
        assert periods(np.array(S), p) == expected
    symmetry([e for e in monomials(6) if max(e) <= 4])


if __name__ == "__main__":
    main()
