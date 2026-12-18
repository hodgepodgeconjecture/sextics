"""A determinant with four independent motions on the cubic family.

Python 3.10+ and python-flint 0.9. The ranks are over two prime fields.
Prepared with OpenAI Codex assistance.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

from flint import nmod_mat


WEIGHTS = (2, 0, 0, 3, 3, 1)
LABELS = (0, 2, 4)
PAIRS = list(product(range(3), repeat=2))
SLOTS = [(2, (LABELS[i] + LABELS[j]) % 6) for i, j in PAIRS] + [
    (3, 0), (3, 0), (3, 3), (3, 3)]
COEFF = (
    585, 172, 648, 239, 837, 861, 284, 491, 668, 902, 913, 546, 931, 541,
    191, 1003, 668, 927, 632, 967, 516, 329, 990, 704, 541, 493, 456, 289,
    967, 690, 651, 73, 309, 424, 317, 531, 509, 921, 54, 761, 623, 881,
    754, 694, 437, 835, 867, 288, 951, 328, 569, 784, 698, 252, 121, 886,
    58, 327, 1004)


@lru_cache(None)
def monomials(d, w):
    return tuple(tuple(s.count(i) for i in range(6))
                 for s in combinations_with_replacement(range(6), d)
                 if sum(WEIGHTS[i] for i in s) % 6 == w % 6)


def inputs(e):
    return [(i, m) for i, slot in enumerate(SLOTS)
            for m in monomials(*slot) if m[2] % 3 == e]


def outputs(e):
    return [m for m in monomials(6, 0) if m[2] % 3 == e]


def forms(slots, coefficients):
    result = [{} for _ in SLOTS]
    for (i, m), a in zip(slots, coefficients, strict=True):
        if a:
            result[i][m] = int(a)
    return result


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(f, g):
    t = defaultdict(int)
    for m, a in f.items():
        for n, b in g.items():
            t[add(m, n)] += a*b
    return t


def linear(*pairs):
    t = defaultdict(int)
    for a, f in pairs:
        for m, b in f.items():
            t[m] += a*b
    return t


def times(X, Y):
    return [linear(*[(1, mul(X[3*i+k], Y[3*k+j])) for k in range(3)])
            for i, j in PAIRS]


def star(M, X):
    """Derivative of the adjugate in direction X, in row order."""
    result = []
    for i, j in PAIRS:
        a, b = [h for h in range(3) if h != j]
        c, d = [h for h in range(3) if h != i]
        s = (-1)**(i+j)
        result.append(linear((s, mul(M[3*a+c], X[3*b+d])),
                             (s, mul(X[3*a+c], M[3*b+d])),
                             (-s, mul(M[3*a+d], X[3*b+c])),
                             (-s, mul(X[3*a+d], M[3*b+c]))))
    return result


def gradient(M):
    P = star(M, M)
    return [{m: b//2 for m, b in P[3*j+i].items()} for i, j in PAIRS] + [
        M[10], M[9], M[12], M[11]]


def variation(M, X):
    P = star(M, X)
    return [P[3*j+i] for i, j in PAIRS] + [X[10], X[9], X[12], X[11]]


def differential(p, factors, e):
    rows = outputs(e)
    index = {m: j for j, m in enumerate(rows)}
    cols = inputs(e)
    A = nmod_mat(len(rows), len(cols), p)
    for j, (i, m) in enumerate(cols):
        for t, c in factors[i].items():
            A[index[add(t, m)], j] = c % p
    return A


def directions(p, M):
    J = differential(p, gradient(M), 0)
    assert (J.nrows(), J.ncols(), J.rank()) == (49, 59, 49)
    slots = inputs(0)
    freeze = [next(j for j, (i, _) in enumerate(slots) if i == h)
              for h in (0, 1, 2, 3, 9, 11)]
    R = J.tolist() + [[int(j == i) for j in range(len(slots))] for i in freeze]
    B, n = nmod_mat(R, p).nullspace()
    assert n == 4
    return [forms(slots, col) for col in B.transpose().tolist()[:n]]


def normal(p, M, motions, e):
    J = differential(p, gradient(M), e)
    C, n = J.transpose().nullspace()
    assert (J.nrows(), J.ncols(), n) == ((27, 20, 7) if e == 1 else (16, 9, 7))
    blocks = [(C.transpose()*differential(p, variation(M, X), e)).tolist()[:n]
              for X in motions]
    for length, bound in enumerate(([7, 14, 15, 15] if e == 1 else [7, 8, 8, 8]), 1):
        for idx in combinations(range(4), length):
            R = [row for i in idx for row in blocks[i]]
            assert nmod_mat(R, p).rank() == bound
    return J.rank()


def trace_ranks(p, M, motions):
    @lru_cache(None)
    def quotient(d, w):
        """Vectors on monomials annihilating the four cubic ideals."""
        mons = monomials(d, w)
        index = {m: j for j, m in enumerate(mons)}
        rows = []
        for i in range(9, 13):
            for m in monomials(d-3, w-SLOTS[i][1]):
                v = [0]*len(mons)
                for t, c in M[i].items():
                    v[index[add(t, m)]] = c
                rows.append(v)
        N, n = nmod_mat(rows, p).nullspace()
        return n, {m: list(map(int, row[:n])) for m, row in zip(mons, N.tolist())}

    for d, dimensions in [(4, [20, 17, 17]), (6, [42, 42, 42])]:
        assert [quotient(d, w)[0] for w in LABELS] == dimensions

    def flatten(U, V):
        v = []
        for A, eps in [(U, 1), (V, -1)]:
            for i, j in PAIRS[:-1]:
                w = eps*(LABELS[i]-LABELS[j]) % 6
                n, basis = quotient(6, w)
                f = A[3*i+j]
                if i == j:
                    f = linear((1, f), (-1, A[8]))
                block = [0]*n
                for m, a in f.items():
                    for l, b in enumerate(basis[m]):
                        block[l] += a*b
                v.extend(x % p for x in block)
        return v

    boundaries = []
    for i, j in PAIRS:
        for m in monomials(4, -LABELS[i]-LABELS[j]):
            B = [{} for _ in PAIRS]
            B[3*i+j] = {m: 1}
            boundaries.append(flatten(times(M, B), times(B, M)))

    stars = [star(M, X) for X in motions]

    def pairing(i, j):
        return flatten(times(motions[j], stars[i]), times(stars[j], motions[i]))

    pairs = [pairing(i, j) for i, j in combinations(range(4), 2)]
    checks = [pairing(i, i) for i in range(4)]
    for (i, j), v in zip(combinations(range(4), 2), pairs):
        checks.append([(x+y) % p for x, y in zip(v, pairing(j, i))])
    assert (len(boundaries), len(boundaries[0])) == (198, 672)
    assert nmod_mat(boundaries, p).rank() == 161
    assert nmod_mat(boundaries+checks, p).rank() == 161
    assert nmod_mat(boundaries+pairs, p).rank() == 167
    return 161, 167


def test(p):
    M = forms(inputs(0), COEFF)
    motions = directions(p, M)
    ranks = trace_ranks(p, M, motions)
    normal_ranks = [normal(p, M, motions, i) for i in (1, 2)]
    print(p, "directions", len(motions), "boundary and augmented ranks", *ranks,
          "normal ranks", *normal_ranks)


if __name__ == "__main__":
    test(1009)
    test(1013)
