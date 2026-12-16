"""Two conic branches at a node of a diagonal polygon. Run with assertions on."""
from itertools import product

import numpy as np
import sympy as sp

from small_denominator_bound import echelon

P = 1009
ROOT = 375
SHIFTS = tuple(e+(0,) for e in product(range(6), repeat=3))
FLIPS = frozenset({(3, 0, 0, 0), (0, 3, 0, 0), (0, 0, 3, 0), (3, 3, 3, 0)})


def coefficients():
    # One coordinate of the conic chart, with the other endpoint at mu=0.
    t, y, z, w, r = sp.symbols("t y z w r")
    f = sp.Poly((y+w*t+r*z*t**2)**6, t)
    assert [f.nth(k) for k in range(1, 5)] == [
        6*y**5*w,
        15*y**4*w**2+6*r*y**5*z,
        20*y**3*w**3+30*r*y**4*w*z,
        15*y**2*w**4+60*r*y**3*w**2*z+15*r**2*y**4*z**2]


def kernel(rows):
    M, pivots = echelon(rows, reduced=True, prime=P)
    assert len(pivots) == 2
    free = [j for j in range(4) if j not in pivots]
    K = np.zeros((4, 2), np.int64)
    K[free, :] = np.eye(2, dtype=np.int64)
    K[pivots, :] = -M[:, free] % P
    assert not (np.array(rows) @ K % P).any()
    return K


def full(forms, degree):
    # Evaluate the homogeneous multiples on (1,s). The Vandermonde is invertible.
    s = np.arange(degree+1)
    multiples = [f*s**k % P for f, d in forms for k in range(degree-d+1)]
    return len(echelon(multiples, prime=P)[1]) == degree+1


def rank_checks():
    assert pow(ROOT, 3, P) == P-1 and pow(ROOT, 2, P) != 1
    Y = np.array([1, 2, 4, -7], dtype=np.int64)
    assert Y.sum() == 0
    exceptional = set()
    for f in SHIFTS[1:]:
        d = np.array([pow(ROOT, i, P) for i in f], dtype=np.int64)
        inv = d**5 % P
        assert Y @ d % P and Y @ inv % P
        K = kernel([Y, Y*inv % P])
        # w_i=y_i*T_i, z_i=d_i*y_i. Eliminate r from the first quadratic.
        s = np.arange(7)
        T = (K[:, :1]+K[:, 1:]*s) % P
        r = (-15*pow(int(6*(Y @ d)), -1, P)*(Y @ (T**2 % P))) % P

        def moment(h, j):
            return (Y*(d**(h % 6) % P) % P) @ (T**j % P) % P

        other = (15*moment(-2, 2)+6*r*moment(-1, 0)) % P
        c = (20*moment(0, 3)+30*r*moment(1, 1)) % P
        cp = (20*moment(-3, 3)+30*r*moment(-2, 1)) % P
        if full([(other[:6], 2), (c[:6], 3), (cp[:6], 3)], 5):
            continue
        exceptional.add(f)
        q = (15*moment(0, 4)+60*r*moment(1, 2)+15*r*r*moment(2, 0)) % P
        qp = (15*moment(-4, 4)+60*r*moment(-3, 2)+15*r*r*moment(-2, 0)) % P
        assert np.array_equal(q, qp) and full([(c, 3), (q, 4)], 6)
    assert exceptional == FLIPS
    print("211 shifts give rank 6 in degree 5. The four single flips give rank 7 in degree 6.")


if __name__ == "__main__":
    coefficients()
    rank_checks()
