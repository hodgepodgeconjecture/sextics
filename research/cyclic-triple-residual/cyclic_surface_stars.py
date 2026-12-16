"""Exact quadratic inequalities for cyclic-surface-stars.md. No optimizer needed."""
from collections import Counter
from itertools import product

import sympy as sp

from cyclic_surface_conics import SPLITS, complement, word
from cyclic_surface_crossings import frequency
from cyclic_surface_grids import label, norm, restrict, shifts
from cyclic_surface_periods import BOX, EVEN, V, weight

COEFF = {
    "113331": 1, "430221": 1, "443001": 1,
    "023223": -1, "113421": -1, "410001": -1, "443331": -1,
}
SIGNAL = {label(h): n for h, n in COEFF.items()}


def blocks(I):
    return [K for K in SPLITS if all(set(a) & set(b)
            for a, b in product((I, complement(I)), (K, complement(K))))]


def paired(I, sides):
    done = set()
    for K in sides:
        if K in done:
            continue
        part = tuple(sorted(set(I) ^ set(K)))
        H = part if part in SPLITS else complement(part)
        assert H in sides and H != K and H not in done
        done.update((K, H))
        if len(I) == 3 and len(K) == 3:
            K, H = H, K
        assert len(I) == 2 or (len(K), len(H)) == (2, 3)
        yield K, H
    assert done == set(sides)


def psd(A):
    """Exact rational symmetric elimination, returning the rank."""
    rank = 0
    while A.rows and not A.is_zero_matrix:
        assert A == A.T and all(x >= 0 for x in A.diagonal())
        assert any(A.diagonal())
        j = next(i for i, x in enumerate(A.diagonal()) if x)
        A.row_swap(j, 0)
        A.col_swap(j, 0)
        A = A[1:, 1:]-A[1:, 0]*A[0, 1:]/A[0, 0]
        rank += 1
    return rank


def verify(row, width):
    E = sp.Matrix([row(h) for h in EVEN])
    basis = E.nullspace()
    if not basis:
        return 0, 0
    U = sp.Matrix.hstack(*basis)
    assert U.rows == width and (E*U).is_zero_matrix
    Q = sp.zeros(U.cols)
    for h, n in SIGNAL.items():
        r = sp.Matrix([row(h)])*U
        Q += n*r.T*r
    return U.cols, psd(Q)


def central(I, sides):
    def row(h):
        if frequency(h, I):
            return [0]*(1+len(sides))
        return [1]+[-int(frequency(h, K) == 0) for K in sides]
    return verify(row, 1+len(sides))


def coupled(I, K, H, k):
    i, = set(I) & set(K)

    def row(h):
        if frequency(h, I) != k:
            return [0, 0]
        a, b = (int(frequency(h, L) == 0) for L in (K, H))
        if not (a and b):
            return [a, b]
        t = h[i]+1
        assert k == 2 and sum(h[j]+1 for j in I) % 6 == 2*t % 6
        return [1, 1 if t % 2 else -1]
    return verify(row, 2)


def phases():
    # If r_I=4 conjugate the coefficients and the relative phase.
    # The second variable absorbs the phase for t=1, including the minus sign.
    for b in (1, 3, 5, -1):
        for t in (1, 2, 4, 5):
            exponent = b*t if 2*t % 6 == 2 else -b*t
            assert (exponent-b) % 6 == (0 if t % 2 else 3)


def grids():
    count = 0
    for I in SPLITS:
        J = complement(I)
        for e, f in product(shifts(I), shifts(J)):
            def value(h):
                if frequency(h, I):
                    return 0
                return norm(restrict(h, I), e)*norm(restrict(h, J), f)

            if not any(map(value, EVEN)):
                count += 1
                assert sum(n*value(h) for h, n in SIGNAL.items()) >= 0
    assert count == 700
    print("Checked the same inequality on all 700 diagonal grids passing vanishing.")


def run():
    phases()
    assert sum(SIGNAL.values()) == -1
    assert all(h in BOX and weight(h) == V for h in SIGNAL)
    a, b = Counter(), Counter()
    for I in SPLITS:
        sides = blocks(I)
        assert len(sides) == {2: 14, 3: 18}[len(I)]
        a[central(I, sides)] += 1
        for K, H in paired(I, sides):
            for k in (1, 2, 3):
                b[coupled(I, K, H, k)] += 1
    assert sum(a.values()) == 25 and sum(b.values()) == 585
    assert [sum(n for (d, r), n in b.items() if d == k) for k in range(3)] == [451, 95, 39]
    print("Central matrices by (kernel dimension, rank)", sorted(a.items()))
    print("Paired matrices by (kernel dimension, rank)", sorted(b.items()))
    grids()


if __name__ == "__main__":
    run()
