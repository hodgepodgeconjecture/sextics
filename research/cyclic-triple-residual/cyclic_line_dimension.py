"""Bound the dimension of the full scheme of lines on the protected sextic at five."""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from nonic_ordinary import rank
from small_denominator_bound import add, monomials, polynomial

# Encode a+b*w by a+5*b, with w^2=2 over F_5.
X = np.arange(25)
A, B = X % 5, X // 5
ADD = (A[:, None]+A) % 5 + 5*((B[:, None]+B) % 5)
NEG = (-A) % 5 + 5*((-B) % 5)
MUL = (np.outer(A, A)+2*np.outer(B, B)) % 5 + 5*((np.outer(A, B)+np.outer(B, A)) % 5)
INV = np.argmax(MUL == 1, axis=1)
BAR = A + 5*((-B) % 5)
POW = np.ones((7, 25), dtype=int)
for power in range(1, 7):
    POW[power] = MUL[POW[power-1], X]
assert np.array_equal(POW[5], BAR) and np.all(MUL[X[1:], INV[1:]] == 1)

MIXED = [tuple(i for i, k in enumerate(m) for _ in range(k))
         for m, c in polynomial.items() if c == 5]
assert len(MIXED) == 6 and len(polynomial) == 12
assert all(polynomial[tuple(6*int(i == j) for i in range(6))] == 7 for j in range(6))


def total(values, axis=-1):
    return (values % 5).sum(axis=axis) % 5 + 5*((values // 5).sum(axis=axis) % 5)


def multiply(left, right):
    return total(MUL[left[:, :, None], right[None, :, :]], axis=1)


def reduce_rows(matrix):
    rows = matrix.copy()
    pivots = []
    for col in range(rows.shape[1]):
        i = len(pivots)
        choices = np.flatnonzero(rows[i:, col])
        if not len(choices):
            continue
        j = i + choices[0]
        rows[[i, j]] = rows[[j, i]]
        pivot = MUL[INV[rows[i, col]], rows[i]]
        rows = ADD[rows, MUL[NEG[rows[:, col, None]], pivot]]
        rows[i] = pivot
        pivots.append(col)
    return rows, pivots


def residuals(p, q):
    """Values of the three divided middle coefficients of 7F(p+zq) modulo five."""
    values = []
    for k, factor in ((2, 1), (3, 3), (4, 1)):
        values.append(MUL[factor, total(MUL[POW[6-k, p], POW[k, q]])])
    for word in MIXED:
        coefficients = [1]
        for i in word:
            coefficients = [ADD[MUL[x, p[:, i]], MUL[y, q[:, i]]]
                            for x, y in zip(coefficients+[0], [0]+coefficients)]
        for j in range(3):
            values[j] = ADD[values[j], coefficients[j+2]]
    return values


@lru_cache(None)
def interpolation(n, degree):
    exponents = list(monomials(degree, n))
    points = np.array([(*m[:-1], 1) for m in exponents])
    evaluation = np.ones((len(points), len(exponents)), dtype=int)
    for i, powers in enumerate(np.array(exponents).T):
        evaluation = MUL[evaluation, POW[powers, points[:, i, None]]]
    identity = np.eye(len(points), dtype=int)
    reduced, pivots = reduce_rows(np.hstack((evaluation, identity)))
    assert pivots == list(range(len(points)))
    inverse = reduced[:, len(points):]
    assert np.array_equal(multiply(inverse, evaluation), identity)
    return points, exponents, inverse


def interpolate(n, degree, evaluate):
    points, exponents, inverse = interpolation(n, degree)
    values = np.array(evaluate(points)).T
    for row in multiply(inverse, values).T:
        yield degree, {m: c for m, c in zip(exponents, row) if c}


def full_piece(forms, n, degree, directory):
    """Test the whole homogeneous piece, expanding each F_25 row in an F_5 basis."""
    basis = list(monomials(degree, n))
    labels = [(m, i) for m in basis for i in (0, 1)]

    def columns():
        for d, form in forms:
            for shift in monomials(degree-d, n):
                for scalar in (1, 5):
                    col = {}
                    for m, c in form.items():
                        a = add(m, shift)
                        value = MUL[scalar, c]
                        col[a, 0] = int(value % 5)
                        col[a, 1] = int(value // 5)
                    yield col

    assert rank(directory, labels, columns(), 5, len(labels)) == len(labels)


def projective_points(r, s):
    yield s
    for i in range(25):
        yield ADD[r, MUL[i, s]]


def exceptional_points(r, s, directory):
    for p in projective_points(r, s):
        # Representatives for p^perp modulo p, setting one coordinate to zero.
        j = np.flatnonzero(p)[0]
        equations = np.vstack((BAR[p], np.eye(6, dtype=int)[j]))
        reduced, pivots = reduce_rows(equations)
        free = sorted(set(range(6))-set(pivots))
        directions = np.eye(6, dtype=int)[free]
        directions[:, pivots] = NEG[reduced[:, free].T]
        assert len(free) == 4 and not multiply(equations, directions.T).any()

        def evaluate(points, i):
            q = multiply(points, directions)
            return [residuals(np.broadcast_to(p, q.shape), q)[i]]

        def norm(points):
            return [total(POW[6, multiply(points, directions)])]

        forms = []
        for i, degree in enumerate((2, 3, 4)):
            forms.extend(interpolate(4, degree, lambda points: evaluate(points, i)))
        forms.extend(interpolate(4, 6, norm))
        full_piece(forms, 4, 12, directory)
    print('All 26 point tests have rank 455 in degree 12 over F_25.')


def containing_planes(r, s, directory):
    u = np.array([2, 5, 1, 0, 0, 0])
    v = np.array([24, 5, 0, 1, 0, 0])
    basis = np.array([r, s, u, v])
    assert len(reduce_rows(basis)[1]) == 4
    assert not multiply(BAR[basis[:2]], basis.T).any()
    assert total(POW[6, u]) == 3
    roots = [t for t in projective_points(u, v) if not total(POW[6, t])]
    assert len(roots) == 6
    for t in roots:
        plane = np.array([r, s, t])
        assert not multiply(BAR[plane], plane.T).any()

        def evaluate(points):
            # A dual point b gives three spanning vectors b_i e_j - b_j e_i.
            axes = [ADD[MUL[points[:, i, None], plane[j]], NEG[MUL[points[:, j, None], plane[i]]]]
                    for i, j in combinations(range(3), 2)]
            return [value for p, q in combinations(axes, 2) for value in residuals(p, q)]

        full_piece(interpolate(3, 6, evaluate), 3, 8, directory)
    print('All six dual-plane tests have rank 45 in degree eight over F_25.')


def exclude_planes():
    # On a plane with independent coordinates 0 and 2 choose a third pivot k.
    triples = np.array(list(product(range(25), repeat=3)))
    rows = triples[total(POW[6, triples]) == 4]
    assert len(rows) == 3150
    for start in range(0, len(rows), 90):
        left = rows[start:start+90]
        products = multiply(BAR[left], rows.T)
        assert np.all(np.sum(products == 0, axis=1) == 120)
        i, j = np.nonzero(products == 0)
        for k in (3, 4, 5):
            p = np.zeros((len(i), 6), dtype=int)
            q = np.zeros_like(p)
            free = sorted(set(range(6))-{0, 2, k})
            p[:, 0] = q[:, 2] = 1
            p[:, free] = left[i]
            q[:, free] = rows[j]
            assert np.any(residuals(p, q), axis=0).all()
    print('No admissible row pair in 3 x 378000 Hermitian plane tests.')


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        subprocess.run(['c++', '-std=c++17', '-O3', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', directory/'rank'], check=True)
        r = np.array([12, 4, 1, 23, 24, 13])
        s = np.array([24, 7, 24, 13, 9, 0])
        exceptional_points(r, s, directory)
        containing_planes(r, s, directory)
        exclude_planes()
