"""Independent check of the explicit lift and the norm of its Jacobian.

Use only the displayed seed and the instance coefficients. First expand
ordinary bivariate polynomials, then eliminate Y^2, simultaneously computing
the derivative with respect to the Weierstrass parameter. The integer
determinant uses the regular representation on the basis 1,r with r^2=3.
"""

import numpy as np
import sympy as sp
from cyclic_elliptic_normal import seed
from small_denominator_bound import polynomial


S = [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1)]
M = np.array([[(z.a, z.b) for z in row] for row in seed()])


def expand(mult):
    # With six factors, degrees never exceed 18 in X and 6 in Y.
    p = np.zeros((19, 7, 2), np.int64)
    p[0, 0, 0] = 1
    for row in mult:
        q = np.zeros_like(p)
        for (i, j), (a, b) in zip(S, row):
            q += np.roll(p @ np.array([[a, b], [3 * b, a]], np.int64), (i, j), axis=(0, 1))
        p = q % 125
    return p


def reduce(p):
    # q tracks the derivative in t at t=20r.
    q = np.zeros_like(p)
    X = np.array([[0, 20], [60, 0]], np.int64)
    for j in range(6, 1, -1):
        for u in (p, q):
            u[:, j - 2] += u[:, j] + np.roll(u[:, j], 3, axis=0) + np.roll(u[:, j], 1, axis=0) @ X
        q[:, j - 2] += np.roll(p[:, j], 1, axis=0)
    return [np.vstack((u[:, 0], u[:17, 1])) % 125 for u in (p, q)]


D = np.zeros((19, 7, 2), np.int64)
grad = np.zeros((6, 19, 7, 2), np.int64)
for powers, k in polynomial.items():
    rows = [i for i, n in enumerate(powers) for _ in range(n)]
    D += int(k) * expand(M[rows])
    for i in set(rows):
        l = rows.copy()
        l.remove(i)
        grad[i] += int(k * powers[i]) * expand(M[l])
c, dt = reduce(D % 125)
assert not np.any(c)
J = [reduce(np.roll(u, (i, j), axis=(0, 1)))[0] for u in grad for i, j in S]
J = np.stack(J[:-1] + [dt], axis=1)
A = J[:, :, 0]
B = J[:, :, 1]
D = sp.Matrix(np.block([[A, 3 * B], [B, A]])).det(method='domain-ge')
assert D % 125 == 25
print('Independent bivariate expansion vanishes modulo 125. Norm determinant modulo 125 equals', D % 125)
