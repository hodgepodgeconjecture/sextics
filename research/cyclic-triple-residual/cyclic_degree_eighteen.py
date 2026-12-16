"""Two-parameter map jets at two degree-18 reductions of the protected problem.

For each of two binary seeds we test the entire orthogonal group on V,P,X,Y.
The group preserves the Fermat reduction. At precision 25 the equation is the
pinned 7F and each orientation is tested separately.
"""
from collections import defaultdict
from functools import reduce
from itertools import combinations, product

import numpy as np
import sympy as sp

from cyclic_genus_four import kernel, rank
from cyclic_genus_four_node import factors, multiply
from small_denominator_bound import echelon, polynomial, source

SEEDS = [
    ((2, 0, 0, 0, 0, 0, 2), (3, 0, 0, 0, 4, 0, 3), (1, 1, 2, 4, 1, 1, 1),
     (1, 4, 2, 1, 1, 4, 1), (1, 0, 1, 0, 1), (0, 1, 0), (0, 1, 0, 0, 0, 1, 0)),
    ((0, 3, 0, 2, 0, 2, 0), (0, 1, 0, 0, 0, 4, 0), (4, 0, 1, 0, 3, 0, 3),
     (3, 0, 4, 0, 2, 0, 1), (2, 0, 3, 0, 3), (1, 0, 2), (0, 1, 0, 0, 0, 4, 0)),
]
SPLIT = [7, 14, 21, 28, 33, 36]


def check_map(forms):
    t = sp.Symbol('t')
    *v, ell, u, d = [sp.Poly(sum(c*t**i for i, c in enumerate(f)), t, modulus=5) for f in forms]
    assert d.degree() == 5 and d.gcd(d.diff()).degree() == 0
    assert ell.degree() == 4 and d.gcd(ell).degree() == 0
    assert reduce(sp.Poly.gcd, v).degree() == 0
    assert rank(np.array([f[-2:] for f in forms[:4]])) == 2
    stationary = reduce(sp.Poly.gcd, (a.diff()*b-b.diff()*a for a, b in combinations(v, 2)))
    if stationary.degree():
        assert stationary.gcd(u).degree() == stationary.degree()
        assert stationary.gcd(u.diff()*d).degree() == 0


def linear_data(forms):
    *b, ell, u, d = forms

    def mul(*terms):
        return multiply(terms, 5)

    partials = [mul(*([v]*5)) for v in b]
    partials.extend([mul(d, d, *([ell]*5)), mul(d, d, d, d, *([u]*5)),
                     (2*mul(d, *([ell]*6)) + 4*mul(d, d, d, *([u]*6))) % 5])
    jac = np.column_stack([np.pad(df, (i, len(v)-1-i))
                           for df, v in zip(partials, forms) for i in range(len(v))])
    assert jac.shape == (37, 43) and rank(jac) == 36
    assert rank(np.delete(jac[:-1], [j-1 for j in SPLIT+[43]], axis=1)) == 34
    assert not np.any(sum(c*multiply(factors(forms, t)[1], 5) for t, c in polynomial.items()) % 5)

    def frame(f):
        a = np.array([(len(f)-1-i)*c for i, c in enumerate(f)])
        b = np.array([i*c for i, c in enumerate(f)])
        return np.stack([a, np.roll(a, 1), np.roll(b, -1), b])

    gauge = np.column_stack([frame(v) for v in forms])
    scale = np.concatenate([i*np.array(v) for i, v in zip((0, 0, 0, 0, -1, -2, 3), forms)])
    gauge = np.vstack([gauge, scale]) % 5
    assert rank(gauge) == 5 and not np.any(jac @ gauge.T % 5)
    reduced, piv = echelon(np.column_stack([jac, np.eye(37, dtype=np.int64)]), True, 5)
    free = [i for i in range(43) if i not in piv]
    frames = echelon(gauge[:, free], prime=5)[1]
    motions = kernel(jac)[[i for i in range(7) if i not in frames]]
    assert rank(np.vstack([gauge, motions])) == 7
    return jac, motions, piv[:36], reduced[:36, 43:], kernel(jac.T)[0]


def fermat_jets(forms, data, order):
    jac, motions, piv, inverse, left = data
    jets = {(0, 0): forms, (1, 0): np.split(motions[0], SPLIT), (0, 1): np.split(motions[1], SPLIT)}
    for n in range(2, order+1):
        def times(a, b):
            out = defaultdict(int)
            for (i, j), v in a.items():
                for (k, l), w in b.items():
                    if i+j+k+l <= n:
                        out[i+k, j+l] += np.convolve(v, w)
            return {t: v % 5 for t, v in out.items()}

        def sixth(a):
            fifth = {}
            for (i, j), v in a.items():
                if 5*(i+j) <= n:
                    w = np.zeros(5*len(v)-4, dtype=np.int64)
                    w[::5] = v
                    fifth[5*i, 5*j] = w
            return times(fifth, a)

        *b, ell, u, d = [{t: np.asarray(y[i]) for t, y in jets.items()} for i in range(7)]
        d2 = times(d, d)
        terms = [sixth(v) for v in b] + [times(d2, sixth(ell)), times(times(d2, d2), sixth(u))]
        for i in range(n+1):
            t = (i, n-i)
            error = sum(v[t] for v in terms if t in v) % 5
            assert left @ error % 5 == 0
            correction = np.zeros(43, dtype=np.int64)
            correction[piv] = -inverse @ error % 5
            assert not np.any((jac @ correction + error) % 5)
            jets[t] = np.split(correction, SPLIT)
    return jets


def rotations():
    rows = np.array([r for r in product(range(5), repeat=4) if sum(x*x for x in r) % 5 == 1])
    matrices = rows[:, None, :]
    for _ in range(3):
        i, j = np.where(np.all((matrices @ rows.T) % 5 == 0, axis=1))
        matrices = np.concatenate([matrices[i], rows[j, None, :]], axis=1)
    assert matrices.shape == (28800, 4, 4)
    return matrices


def orient(r, forms):
    a = r @ np.stack(forms[:4]) % 5
    return [a[:, i, :] for i in range(4)] + [np.tile(v, (len(r), 1)) for v in forms[4:]]


def batch_product(a, b):
    # Convolve the two binary forms separately at each orientation.
    out = np.zeros((len(a), a.shape[1]+b.shape[1]-1), dtype=np.int64)
    if b.shape[1] > a.shape[1]:
        a, b = b, a
    for i in range(b.shape[1]):
        out[:, i:i+a.shape[1]] += a*b[:, i, None]
    return out % 25


def errors(jets, n, equation):
    def times(a, b):
        out = defaultdict(int)
        for (i, j), v in a.items():
            for (k, l), w in b.items():
                if i+j+k+l <= n:
                    out[i+k, j+l] += batch_product(v, w)
        return {t: x % 25 for t, x in out.items()}

    def evaluate(parts):
        if len(parts) == 1:
            return parts[0]
        j = len(parts)//2
        return times(evaluate(parts[:j]), evaluate(parts[j:]))

    forms = [{t: y[i] for t, y in jets.items()} for i in range(7)]
    result = defaultdict(int)
    for m, c in equation.items():
        for t, v in evaluate(factors(forms, m)[1]).items():
            if sum(t) == n:
                result[t] += c*v
    return {t: y % 25 for t, y in result.items()}


def lift(forms):
    check_map(forms)
    data = linear_data(forms)
    _, _, piv, inverse, left = data
    seed = fermat_jets(forms, data, 13)
    r = rotations()
    a = errors({(0, 0): orient(r, forms)}, 0, {source: 1})[0, 0]
    r = r[a @ left % 5 != 0]
    counts = [len(r)]
    jets = {}
    for n in range(7):
        for i in range(n+1):
            jets[i, n-i] = orient(r, seed[i, n-i])
        keep = np.ones(len(r), dtype=bool)
        for t, y in errors(jets, n, polynomial).items():
            assert not np.any(y % 5)
            keep &= (y//5 @ left % 5 == 0)
            # The original Jacobian is for F. The record substitution used 7F.
            fix = np.zeros((len(r), 43), dtype=np.int64)
            fix[:, piv] = -3*(y//5) @ inverse.T % 5
            fix[:, :28] = (r @ fix[:, :28].reshape(-1, 4, 7) % 5).reshape(-1, 28)
            jets[t] = [v+5*w for v, w in zip(jets[t], np.split(fix, SPLIT, axis=1))]
        r = r[keep]
        counts.append(len(r))
        if not len(r):
            break
        jets = {t: [v[keep] for v in y] for t, y in jets.items()}
        assert all(not np.any(y % 25) for y in errors(jets, n, polynomial).values())
    return counts


if __name__ == '__main__':
    for seed, expected in zip(SEEDS, ([15360, 3072, 172, 4, 0], [24000, 4944, 252, 0])):
        result = lift(seed)
        assert result == expected
        print('Degree 18, jets through order 13 at five. Pairing and successive lifts mod 25:', result)
