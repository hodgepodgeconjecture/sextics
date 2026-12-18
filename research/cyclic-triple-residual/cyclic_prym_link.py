"""Residual curves of a complete intersection. Prepared with OpenAI Codex assistance.

Python 3.10 or later with python-flint. Run without -O.
"""

from itertools import combinations_with_replacement

from flint import nmod_mat, nmod_mpoly_ctx

BASIS = [
    [6, 30, 10, -15, 10, -10],
    [25, 21, 20, 15, -25, 5],
    [0, -20, 26, -25, 0, 25],
    [-30, -5, -15, -19, -30, -10],
    [-10, 0, -5, 30, 11, -25],
    [30, 0, -30, -25, -10, 6],
]


def exponents(d):
    for v in combinations_with_replacement(range(6), d):
        yield tuple(v.count(i) for i in range(6))


def labels(variables):
    for e in exponents(6):
        i, _j, l, p, q, r = e
        if max(e) <= 4 and (2 * i + 3 * (p + q) + r) % 6 == 3 and l % 3 < 2:
            f = 1
            for x, n in zip(variables, e):
                f *= x**n
            yield f


def check(prime):
    R = nmod_mpoly_ctx.get(tuple("abcdef"), prime)
    X = R.gens()

    def rank(vectors, d, order):
        cols = [e for e in exponents(d) if max(sum(e[:3]), sum(e[3:])) < order]
        return nmod_mat([[int(f[e]) for e in cols] for f in vectors], prime).rank()

    def pieces(Y):
        u, v, T, x, y, w = Y
        first = 7 * (u**6 + v**6 + T**6) + 5 * u**3 * T**3
        last = 7 * (x**6 + y**6 + w**6)
        mixed = 5 * (
            (u * y * w + v * x * y) * T**3
            + u**3 * v * x * y
            + u**2 * x * y * w**2
            + u * v * y**3 * w
        )
        return first, last, mixed

    first, last, mixed = pieces(X)
    F0 = first + last
    F = F0 + mixed
    A = X[0] ** 3 * X[3] ** 3
    assert rank([F0], 6, 6) == 0
    assert rank([F], 6, 6) == 1
    assert rank([A, F0], 6, 4) == rank([A, F], 6, 4) == 1
    assert rank([F0], 6, 4) == rank([F], 6, 4) == 0
    assert rank(list(labels(X)), 6, 4) > 0

    assert all(
        (a - int(i == j)) % 5 == 0 for i, b in enumerate(BASIS) for j, a in enumerate(b)
    )
    assert nmod_mat(BASIS, prime).det() != 0
    Y = [sum(v * w for v, w in zip(b, X)) for b in BASIS]
    F = sum(pieces(Y))
    L = X[0] + X[3]
    targets = [L * a for a in labels(Y)]
    assert len(targets) == 67
    multiples = [x * F for x in X]
    gradients = [L * x * F.derivative(i) for x in X for i in range(6)]
    # Euler's relation accounts for one shared direction.
    ranks = (
        rank(multiples, 7, 5),
        rank(multiples + gradients, 7, 5),
        rank(multiples + gradients + targets, 7, 5),
    )
    assert ranks == (6, 41, 108)
    # Every nonzero linear difference already gives a nonzero lifting obstruction.
    assert rank(multiples, 7, 7) == 6
    print(prime, "Split lift and protected obstruction checked. Ranks", *ranks)


if __name__ == "__main__":
    for p in (1009, 1013):
        check(p)
