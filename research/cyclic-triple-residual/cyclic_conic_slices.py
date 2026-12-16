"""Dimension bounds for smooth conic reductions on paired planes at five."""
from collections import Counter
from functools import lru_cache
from itertools import product

import numpy as np

from cyclic_line_dimension import ADD, INV, MUL, NEG, POW, multiply, reduce_rows, total
from cyclic_two_parameter_simplicity import MIXED, SECOND, layers
from small_denominator_bound import add, monomials, source


def terms(d):
    return list(monomials(d, 3))


Q = terms(2)
H = terms(4)
FULL = terms(6)
BOX = [m for m in FULL if max(m) < 5]
# Six multiplication matrices for quadrics times quartics in the truncated ring.
PRODUCT = np.array([[[int(add(x, y) == z) for y in H] for z in BOX] for x in Q])
assert PRODUCT.shape == (6, 19, 15)


def pairings(items):
    if not items:
        yield ()
        return
    for j in items[1:]:
        for rest in pairings([i for i in items[1:] if i != j]):
            yield ((items[0], j),) + rest


def planes():
    roots = np.flatnonzero(POW[6] == 4)
    for pairs in pairings(list(range(6))):
        for values in product(roots, repeat=3):
            plane = np.zeros((6, 3), dtype=int)
            for k, (i, j) in enumerate(pairs):
                plane[i, k] = 1
                plane[j, k] = values[k]
            yield plane


def restrict(plane, polynomial):
    """Each of the six coordinates restricts to a scalar times one variable."""
    result = np.zeros(19, dtype=int)
    for m, coeff in polynomial.items():
        powers = tuple(np.array(m) @ (plane != 0))
        if powers not in BOX:
            continue
        value = coeff % 5
        for a, scale in zip(m, plane.max(axis=1)):
            value = MUL[value, POW[a, scale]]
        j = BOX.index(powers)
        result[j] = ADD[result[j], value]
    return result


def conics():
    assert Q == [(0, 0, 2), (0, 1, 1), (0, 2, 0), (1, 0, 1), (1, 1, 0), (2, 0, 0)]
    for j in range(6):
        for tail in product(range(5), repeat=5-j):
            g = np.array([0]*j + [1] + list(tail))
            l, m, n, o, p, q = g
            if (4*l*n*q + m*o*p - l*p*p - n*o*o - q*m*m) % 5:
                yield g


def split(matrix):
    """Return a partial inverse, independent cokernel tests and a kernel basis."""
    n, m = matrix.shape
    reduced, pivots = reduce_rows(np.hstack((matrix, np.eye(n, dtype=int))))
    pivots = [i for i in pivots if i < m]
    r = len(pivots)
    inverse = np.zeros((m, n), dtype=int)
    inverse[pivots] = reduced[:r, m:]
    tests = reduced[r:, m:]
    free = sorted(set(range(m))-set(pivots))
    kernel = np.eye(m, dtype=int)[free]
    kernel[:, pivots] = NEG[reduced[:r, free].T]
    assert np.array_equal(multiply(multiply(matrix, inverse), matrix), matrix)
    assert not multiply(tests, matrix).any() and not multiply(matrix, kernel.T).any()
    return inverse, tests, kernel


def conic_system(g):
    inverse, tests, kernel = split(np.einsum('i,ijk->jk', g, PRODUCT) % 5)
    assert len(kernel) == 0 and len(tests) == 4
    return g, inverse, tests


def candidates():
    ms = list(planes())
    images = np.array([restrict(m, MIXED) for m in ms])
    gs, inverses, tests = map(np.array, zip(*(conic_system(g) for g in conics())))
    assert len(ms) == 3240 and len(gs) == 3100 and tests.max() < 5
    for start in range(0, len(ms), 100):
        block = images[start:start+100]
        ok = np.ones((len(gs), len(block)), dtype=bool)
        # Test the two prime-field coordinates separately, since g is over F_5.
        for coeffs in (block % 5, block // 5):
            values = (tests.reshape(-1, 19) @ coeffs.T) % 5
            ok &= ~values.reshape(len(gs), 4, -1).any(axis=1)
        for i, j in zip(*np.nonzero(ok)):
            g = gs[i]
            h = multiply(inverses[i], block[j, :, None])[:, 0]
            assert np.array_equal(multiply(total(MUL[PRODUCT, g[:, None, None]], 0),
                                           h[:, None])[:, 0], block[j])
            yield ms[start+j], g, h


def differential(g, h):
    # Delete the first nonzero coordinate of g to fix the projective scale.
    pivot = np.flatnonzero(g)[0]
    left = total(MUL[PRODUCT, h]).T
    right = total(MUL[PRODUCT, g[:, None, None]], 0)
    matrix = np.delete(np.hstack((left, right)), pivot, axis=1)
    inverse, tests, kernel = split(matrix)
    return np.insert(inverse, pivot, 0, axis=0), tests, np.insert(kernel, pivot, 0, axis=1)


@lru_cache(None)
def indices(n, d):
    """All products of two positive orders contributing to total degree d."""
    labels = [a for k in range(1, d+1) for a in monomials(k, n)]
    index = {a: i for i, a in enumerate(labels)}
    start = next(i for i, a in enumerate(labels) if sum(a) == d)
    pairs = [(i, j, index[add(a, b)]-start)
             for i, a in enumerate(labels[:start]) for j, b in enumerate(labels[:start])
             if sum(a)+sum(b) == d]
    return labels, start, np.array(pairs).T


def quadratic_terms(series, n, d):
    labels, start, (u, v, dst) = indices(n, d)
    products = MUL[series[u, :6, None], series[v, None, 6:]]
    basis = PRODUCT.transpose(0, 2, 1).reshape(90, 19)

    def collect(digits):
        sums = np.zeros((len(labels)-start, 6, 15), dtype=int)
        np.add.at(sums, dst, digits)
        return (sums.reshape(-1, 90) @ basis).T % 5

    return collect(products % 5) + 5*collect(products // 5)


def finite_slice(equations, n, degree):
    labels, start, _ = indices(n, degree)
    index = {a: i for i, a in enumerate(labels)}
    rows = []
    for equation in equations:
        for shift in [(0,)*n] + [a for a in labels if sum(a) <= degree-2]:
            row = np.zeros(len(labels), dtype=int)
            for i in np.flatnonzero(equation):
                j = index.get(add(labels[i], shift))
                if j is not None:
                    row[j] = equation[i]
            if row.any():
                rows.append(row)
    if not rows:
        return False
    matrix = np.array(rows)
    r = len(reduce_rows(matrix)[1])
    s = len(reduce_rows(matrix[:, :start])[1])
    return r-s == len(labels)-start


def slice_bound(inverse, tests, directions):
    n = len(directions)
    series = directions
    equations = np.zeros((n, n), dtype=int)
    for d in range(2, 11 if n == 1 else 7):
        error = quadratic_terms(series, n, d)
        obs = multiply(tests, error)
        if n == 1 and obs.any():
            return d
        series = np.vstack((series, NEG[multiply(inverse, error)].T))
        equations = np.hstack((equations, obs))
        if n > 1 and d >= 3 and finite_slice(equations, n, d):
            return d
    return None


def bound(inverse, tests, kernel):
    n = len(tests)
    assert len(kernel) == n+1
    if n == 0:
        return 1
    rng = np.random.default_rng(170)
    for _ in range(4):
        projection = rng.integers(0, 25, (n, n+1))
        if len(reduce_rows(projection)[1]) != n:
            continue
        d = slice_bound(inverse, tests, multiply(projection, kernel))
        if d:
            return d
    raise AssertionError('No finite slice found')


def moments(plane, g, h, kernel, labels):
    """Alternating determinant for the divided normal map, up to nonzero factors."""
    j = next(i for i in range(3) if g[Q.index(tuple(2*int(i == k) for k in range(3)))])
    square = tuple(2*int(j == k) for k in range(3))
    leading = g[Q.index(square)]

    @lru_cache(None)
    def residue(m):
        if any(m[i] >= 5 for i in range(3) if i != j):
            return 0
        if m[j] < 2:
            assert sum(m) == 9 and m[j] == 1
            return 1
        rest = tuple(a-b for a, b in zip(m, square))
        value = 0
        for a, c in zip(Q, g):
            if c and a != square:
                value = ADD[value, MUL[c, residue(add(a, rest))]]
        return NEG[MUL[INV[leading], value]]

    columns = []
    for direction in kernel:
        e, k = direction[:6], direction[6:]
        ordinary = {a: 0 for a in FULL}
        for i, a in enumerate(Q):
            for l, b in enumerate(H):
                v = ADD[MUL[e[i], h[l]], MUL[g[i], k[l]]]
                ordinary[add(a, b)] = ADD[ordinary[add(a, b)], v]
        assert all(ordinary[a] == 0 for a in BOX)
        linear = {tuple(x-5*int(i == j) for i, x in enumerate(a)): c
                  for a, c in ordinary.items() if c and a[j] >= 5}
        columns.append((linear, e))

    (left, e), (right, f) = columns
    for label in labels:
        # The omitted scalar multiplying the restricted monomial is a unit.
        m = tuple(np.array(label) @ (plane != 0))
        value = 0
        for linear, quad in ((left, f), (right, NEG[e])):
            for a, c in linear.items():
                for b, v in zip(Q, quad):
                    if v:
                        value = ADD[value, MUL[MUL[c, v], residue(add(m, add(a, b)))]]
        yield int(value)


def verify():
    counts = Counter()
    diagnostic = Counter()
    orders = Counter()
    labels = layers()[0]
    for plane, g, h in candidates():
        inverse, tests, kernel = differential(g, h)
        n = len(kernel)
        d = bound(inverse, tests, kernel)
        counts[n, d] += 1
        if n != 2:
            continue
        if multiply(tests, restrict(plane, SECOND)[:, None]).any():
            continue
        if multiply(tests, quadratic_terms(kernel, 2, 2)).any():
            continue
        values = list(moments(plane, g, h, kernel, labels))
        assert not values[labels.index(source)]
        diagnostic[any(values)] += 1
        if any(values):
            series = kernel
            for order in range(2, 6):
                error = quadratic_terms(series, 2, order)
                if multiply(tests, error).any():
                    orders[order] += 1
                    break
                series = np.vstack((series, NEG[multiply(inverse, error)].T))
    print('Counts by (tangent dimension, slice degree):', sorted(counts.items()))
    print('Nonzero divided test among 41 labels:', diagnostic[True], 'of', sum(diagnostic.values()))
    print('Orders before slicing for the nonzero tests:', sorted(orders.items()))
    totals = Counter()
    for (n, d), count in counts.items():
        assert d <= {1: 1, 2: 10, 3: 6, 5: 6}[n]
        totals[n] += count
    assert totals == {1: 2852, 2: 2096, 3: 332, 5: 12}
    assert diagnostic == {True: 114, False: 84}
    assert orders == {3: 36, 5: 78}


if __name__ == '__main__':
    verify()
