"""Three tangent directions on a sextic and on a family of cyclic surfaces.

Exact modular witnesses for the linear lifting argument in
cyclic-prym-surface-higgs.md. No flat map or certificate is inferred.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations, combinations_with_replacement
from random import Random

from flint import nmod_mat, nmod_poly
import numpy as np

from small_denominator_bound import add, gradient, monomials, polynomial, units, weight


NT = 3
PAIRS = list(combinations_with_replacement(range(NT), 2))
CHAR = (0, 0, 1)
BOTTOM = 26
N = BOTTOM + 1


def matrix(a, p):
    return nmod_mat(a.tolist(), p)


def array(a):
    return np.array(a.tolist(), dtype=np.int64)


def kernel(a, p):
    b, k = matrix(a, p).nullspace()
    return array(b)[:, :k]


def rank(a, p):
    return matrix(a, p).rank()


def rows(a, p):
    b, r = matrix(a, p).rref()
    return array(b)[:r]


def right(a, p):
    # Right inverse from pivot columns
    b = rows(a, p)
    assert len(b) == len(a)
    cols = (b != 0).argmax(axis=1)
    result = np.zeros(a.T.shape, dtype=np.int64)
    result[cols] = array(matrix(a[:, cols], p).inv())
    return result


def reduction(d, p):
    # Reduce monomials of degree d in the character CHAR using one
    # partial per overflow. Check all remaining multiples independently.
    group = [m for m in monomials(d) if weight(m) == CHAR]
    high = [m for m in group if max(m) > 4]
    box = [m for m in group if max(m) <= 4]
    index = {m: i for i, m in enumerate(high + box)}
    r = len(high)
    a = nmod_mat(r, len(group), p)
    for i, m in enumerate(high):
        j = next(j for j in range(6) if m[j] >= 5)
        t = tuple(x - 5*y for x, y in zip(m, units[j]))
        for n, v in gradient[j].items():
            a[i, index[add(t, n)]] = v
    a, rk = a.rref()
    assert rk == r and all(a[i, i] == 1 for i in range(r))
    b = np.array([[int(a[i, j]) for j in range(r, len(group))] for i in range(r)])
    proj = np.vstack([-b, np.eye(len(box), dtype=np.int64)]) % p
    for g in gradient:
        for t in monomials(d-5):
            if add(next(iter(g)), t) in index:
                assert not np.any(sum(proj[index[add(t, n)]] * int(v)
                                      for n, v in g.items()) % p)
    return index, proj, box


def sextic(p):
    t = [m for m in monomials(6) if max(m) <= 4 and weight(m) == (0, 0, 0)]
    mixed = [m for m in polynomial if max(m) < 6]
    assert len(mixed) == 6 and set(mixed) <= set(t)
    rng = Random(2026)
    directions = np.array([[int(m in mixed) for m in t]] +
                          [[rng.randint(-2, 2) for m in t] for _ in range(2)])
    assert rank(directions, p) == rank(directions, 5) == NT
    source = [m for m in monomials(6) if max(m) <= 4 and weight(m) == CHAR]
    maps = []
    for d in (12, 18):
        index, proj, target = reduction(d, p)
        mult = np.array([[proj[index[add(u, e)]] for e in source] for u in t])
        g = directions @ mult.reshape(len(t), -1) % p
        maps.append(g.reshape(NT, len(source), -1).transpose(0, 2, 1))
        source = target
    return np.hstack(maps[0]), maps[1]


def inverse(a, f):
    g, y, _ = a.xgcd(f)
    assert g == 1
    return y % f


def surface(p):
    d = 3*N
    rng = Random(8)
    x = nmod_poly([0, 1], p)
    one = x**0

    def triple():
        return [0*x] + [nmod_poly([rng.randint(-9, 9) for _ in range(d+1)], p)
                        for _ in range(3)]

    roots = triple()
    moving = [triple() for _ in range(NT)]
    used = one
    evaluations, first, second = [], [], []
    for i, j in combinations(range(4), 2):
        f = roots[i] - roots[j]
        assert f.degree() == d and f.gcd(used) == 1
        used = used*f
        u = roots[i] % f
        den = one
        for k in range(4):
            if k not in (i, j):
                den = den * (u - roots[k])
        deriv_inv = inverse(f.derivative(), f)
        speeds = [(v[j] - v[i])*deriv_inv % f for v in moving]

        def block(a, shift):
            # Evaluate a*(Q + U R) at this block of d crossings.
            cols = []
            for term, bound in [(a, 5*N), (a*u % f, 2*N)]:
                for _ in range(bound+1-shift):
                    cols.append([int(term[k]) for k in range(d)])
                    term = term*x % f
            return np.array(cols).T

        def trace_map(a):
            # Sum a*P*g over f=0, for monomials P of degrees 0 through
            # N-2 and arbitrary g in the power basis modulo f.
            term = (a*f.derivative()*pow(int(f[d]), -1, p)) % f
            moments = []
            for _ in range(d+N-2):
                moments.append(int(term[d-1]))
                term = term*x % f
            return np.array([moments[k:k+d] for k in range(N-1)])

        evaluations.append(block(one, 0))
        first.append(np.hstack([block(s, 2) for s in speeds]))
        factor = inverse(den, f)
        second.append(np.vstack([trace_map(factor*s % f) for s in speeds]))

    red = np.vstack(evaluations)
    full = np.vstack(first)
    dual = np.hstack(second)
    assert not np.any(dual @ red % p)
    assert rank(red, p) == red.shape[1] == 191
    r = red.shape[1]
    m = rows(np.hstack([red, full]), p)[r:, r:]
    assert m.shape == (267, NT*187)
    n = dual @ full % p
    coeff = n @ right(m, p) % p
    assert np.array_equal(coeff @ m % p, n)
    return m, coeff.reshape(NT, BOTTOM, -1)


def blocks(a):
    return np.stack(np.hsplit(a, NT))


def twice(m, n, p):
    z = n[:, None] @ blocks(m) % p
    assert np.array_equal(z, z.transpose(1, 0, 2, 3))
    return np.vstack([z[i, j] for i, j in PAIRS])


def run(p):
    m, n = sextic(p)
    a, c = surface(p)
    y = twice(m, n, p)
    j = twice(a, c, p)
    assert m.shape == (119, NT*41) and rank(m, p) == 119
    assert n.shape == (NT, BOTTOM, 119) and rank(np.vstack(n), p) == 78
    assert rank(y, p) == 41 and rank(j, p) == 156
    k = kernel(m, p)
    assert k.shape == (NT*41, 4)
    components = np.hstack(k.reshape(NT, 41, -1))
    assert rank(components, p) == 12
    print(p, "First and second maps", 119, 78, 41, 267, 156)

    u = kernel(a, p)
    lift = (j @ u.reshape(NT, 187, -1) % p).reshape(NT*156, -1)
    assert lift.shape == (468, 294) and rank(lift, p) == 294
    test = kernel(lift.T, p).T
    # For each relation, the 18 rows are indexed by (component, pair).
    values = [(y @ v.reshape(NT, 41).T % p).T.reshape(18, BOTTOM) for v in k.T]
    eq = np.vstack([(test.reshape(-1, 18, BOTTOM).transpose(0, 2, 1) @ h
                     % p).reshape(len(test), -1) for h in values])
    assert rank(eq, p) == 384
    free = kernel(eq, p)
    print("Lift rank, independent conditions, free entries", 294, 384, free.shape[1])

    rng = Random(45)

    def sample(h, w):
        return np.array([[rng.randrange(p) for _ in range(w)] for _ in range(h)])

    b = (free @ sample(free.shape[1], 1) % p).reshape(BOTTOM, BOTTOM)
    assert rank(b, p) == BOTTOM
    desired = np.column_stack([(h @ b.T % p).ravel() for h in values])
    coeff = right(lift.T, p).T @ desired % p
    assert np.array_equal(lift @ coeff % p, desired)
    target = np.hstack((u @ coeff % p).reshape(NT, 187, -1))

    # Extend the prescribed 12 images, then correct on their complement.
    left = right(components.T, p).T
    start = target @ left % p
    wanted = (b @ y.reshape(len(PAIRS), BOTTOM, 41) % p).reshape(156, 41)
    freedom = kernel(j, p)
    projector = (np.eye(41, dtype=np.int64) - components @ left) % p
    top = (start + right(j, p) @ (wanted - j @ start % p)
           + (freedom @ sample(freedom.shape[1], 41) % p) @ projector) % p
    assert np.array_equal(top @ components % p, target)
    assert np.array_equal(j @ top % p, wanted)
    middle = (np.hstack(blocks(a) @ top) % p) @ right(m, p) % p
    assert np.array_equal(blocks(a) @ top % p, middle @ blocks(m) % p)
    assert np.array_equal(c @ middle % p, b @ n % p)
    assert rank(top, p) == 41 and rank(middle, p) == 119
    print("Verified all arrows, ranks", 41, 119, 26)

    # Splitting on the original one-parameter line
    assert rank(y[:BOTTOM], p) == BOTTOM
    assert rank(blocks(m)[0], p) == 41 and rank(blocks(a)[0], p) == 187
    assert rank(np.hstack([middle, blocks(a)[0]]), p) == 265
    print("First direction, joint rank", 265)


if __name__ == "__main__":
    for prime in (1009, 1013):
        run(prime)
