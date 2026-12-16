"""Exact linear algebra for the fixed-a Fano variation.

The companion notes supply the Hodge and field arguments. This script
checks the character bases, product decompositions, commutant, middle
elimination, second-order obstruction and the leading multiplication.
Prepared with OpenAI Codex assistance.
"""

from collections import Counter
from itertools import combinations_with_replacement, product

import numpy as np
import sympy as sy

from cyclic_five_direction_growth import rank
from cyclic_two_parameter_simplicity import MIXED, SECOND, layers


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def weight(m):
    return sum(x*y for x, y in zip(m, (2, 0, 3, 3, 1))) % 6


def without_T(d, k):
    return {m[:2]+m[3:]: v for m, v in d.items() if m[2] == k}


def times(f, g):
    result = Counter()
    for a, x in f.items():
        for b, y in g.items():
            result[add(a, b)] += x*y
    return result


def plus(f, g):
    result = Counter(f)
    result.update(g)
    return result


def shifts(X, Y, f):
    index = {m: i for i, m in enumerate(Y)}
    out = np.zeros((len(X), len(Y)), dtype=np.int64)
    for j, m in enumerate(X):
        for e, c in f.items():
            n = add(m, e)
            if n in index:
                out[j, index[n]] += c
    return out


def w_power(m):
    return sum(i*j for i, j in zip(m, (2, 0, 3, 3, 1)))


def basis_and_labels():
    box = [m for m in product(range(5), repeat=5) if weight(m) == 3]
    X, Y, Z = ([m for m in box if sum(m) == n] for n in (3, 9, 15))
    assert (len(X), len(Y), len(Z)) == (8, 64, 23)
    full = dict.fromkeys(layers()[0], 1)
    U, J = list(without_T(full, 0)), list(without_T(full, 3))
    assert len(U) == 33 and set(J) == set(X)
    assert all(w_power(m) in (3, 9) for m in X)
    for m in U:
        assert weight(m) == 3
        G = next(g for g in X if all(i <= j for i, j in zip(g, m)))
        K = tuple(i-j for i, j in zip(m, G))
        assert sum(K) == 3 and weight(K) == 0
        assert w_power(G)+w_power(K) == w_power(m)
    print("Hodge layers 8, 64, 23 and all 33+8 factorizations OK")
    return X, Y, Z, U


def ends(left, right):
    # In row convention the end matrices satisfy A B = B C.
    rows = []
    for i, j in combinations_with_replacement(range(len(left)), 2):
        B = left[i] @ right[j]
        assert np.array_equal(B, left[j] @ right[i])
        rows.append(np.hstack((np.kron(np.eye(8, dtype=np.int64), B.T),
                               -np.kron(B, np.eye(23, dtype=np.int64)))))
    system = np.vstack(rows)
    assert system.shape == (2760, 593)
    for p in (101, 109):
        assert rank(system, p) == 592
        print("End commutant rank 592 of 593 modulo", p)


def middle(Y, left, right):
    # Each test may include an unknown invertible diagonal column scaling.
    tests = [np.vstack(left), np.hstack(right).T]
    remaining = list(range(len(Y)))
    sizes = []
    for _ in range(2):
        for test in tests:
            R, pivots = sy.Matrix(test[:, remaining]).rref()
            units = {j for i, j in enumerate(pivots)
                     if sum(x != 0 for x in R.row(i)) == 1}
            remaining = [k for j, k in enumerate(remaining) if j not in units]
            sizes.append(len(remaining))
    assert sizes == [60, 2, 1, 1]
    assert [Y[i] for i in remaining] == [(4, 0, 4, 0, 1)]
    assert all(not matrix[:, remaining].any() for matrix in tests)
    print("Middle columns", sizes, "leaving only u^4 x^4 w")
    return Y[remaining[0]]


def obstruction(xi, Z, velocity):
    # O = sum_i H_i partial_i velocity - velocity sum_i partial_i H_i.
    # The accumulator stores 6 O, after reduction by the Fermat Jacobian.
    raw = Counter()
    for m, x in velocity.items():
        z = add(xi, m)
        i = next(i for i, k in enumerate(z) if k >= 5)
        for n, y in velocity.items():
            t = tuple(k+l-6*int(i == j) for j, (k, l) in enumerate(zip(z, n)))
            v = x*y*(n[i]-(z[i]-5))
            if not v:
                continue
            assert min(t) >= 0 and sum(t) == 15 and weight(t) == 3
            if max(t) <= 4:
                assert t in Z
                raw[t] += v
    assert {m: x for m, x in raw.items() if x} == {
        (3, 1, 4, 4, 3): 4, (4, 0, 4, 3, 4): 4, (4, 4, 2, 4, 1): 1,
    }
    print("Second-order obstruction coefficients after scaling by six", 4, 4, 1)


def symbol_transform():
    a, L = sy.symbols("a L")
    b = (2/a+1/(a+sy.Rational(1, 4)))/6
    def raising(f):
        return 2*a*L*f-f.diff(L)

    def delta(f):
        return f.diff(a)-(L**2+b)*f

    f = sy.Function("test")(L, a)
    assert sy.cancel(raising(delta(f))-delta(raising(f))) == 0
    assert sy.cancel(raising(L*f)-L*raising(f)+f) == 0
    phi = [L]
    for _ in range(5):
        phi.append(raising(phi[-1]).expand())
    assert sy.cancel(phi[1]+delta(2*a)-1/(12*(a+sy.Rational(1, 4)))) == 0
    for m in range(4):
        assert sy.cancel(6*phi[m+2]+3*L*phi[m+1]-(3*m+1)*phi[m]
                         -delta(-6*a*(4*a+1)*phi[m])) == 0
    print("All-layer commutators and first four T-gradient relations OK")


def main():
    symbol_transform()
    X, Y, Z, U = basis_and_labels()
    M, N = without_T(MIXED, 0), without_T(SECOND, 0)
    L, B = without_T(MIXED, 3), without_T(SECOND, 3)
    assert all(weight(m) == 0 and sum(m) == 3 for m in L.keys() | B.keys())
    moves = [M, N, times(L, L), times(L, B), times(B, B)]
    assert all(sum(m) == 6 and weight(m) == 0 for V in moves for m in V)
    left = [shifts(X, Y, V) for V in moves]
    right = [shifts(Y, Z, V) for V in moves]
    ends(left, right)
    xi = middle(Y, left, right)
    obstruction(xi, Z, plus(M, times(L, L)))
    leading = shifts(U, Y, plus(L, B))
    assert leading.shape == (33, 64)
    for p in (101, 109):
        assert rank(leading, p) == 33
        print("Fermat multiplication rank 33 modulo", p)


if __name__ == "__main__":
    main()
