"""Check the two cone motions in the spatial Jacobian.

Only the two tangent vectors use cyclic_prym_cone. All derivatives of
the determinant and factors here use univariate interpolation.
Python 3.10+, python-flint 0.9 and NumPy. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import numpy as np

from cyclic_prym_cone import SEEDS, arcs, inv, mat
from cyclic_prym_determinant_direct import adjugate, det, points, signs
from cyclic_prym_determinant_pair import WEIGHTS, monomials


def entries(data, p):
    u, v, Z, x, y, w, a, r, s, p0, p1, p2, l0, l1, m0, m1 = data
    k = 5*pow(7, -1, p) % p
    i = next(j for j in range(p) if j*j % p == p-1)
    _, A, B = SEEDS[p]
    V, W = a*v % p, (r*x+s*y) % p
    U, L = V*W**2 % p, V**2*W % p
    Y = V*W % p
    c = (u**3+U+k*(Z+v*x*y)) % p
    d = (w**3+L) % p
    h = W*c+V*d+k*((u*w+Y)*x*y+v*y**3+y*Z)
    S = Z+k*pow(2, -1, p)*(U+Y*y+v*x*y)
    D = v**3+v*(p0*x*x+p1*x*y+p2*y*y)

    def cub(coeff):
        return sum(x**(3-j)*y**j*t for j, t in enumerate(coeff))

    f = cub(A)+v*v*(l0*x+l1*y)
    g = cub(B)+v*v*(m0*x+m1*y)
    return np.column_stack([V, w, -u*c, w, u, h, u, W, -w*d, S+i*D, S-i*D, f, g]) % p


def run(p):
    n = 870
    k = 5*pow(7, -1, p) % p
    _, tangent = arcs(p, 1)
    spatial = points(p, n)
    u, v, Z, x, y, w = spatial.T
    Z[:] = -k*pow(2, -1, p)*(u**3+u*w*y+v*x*y) % p
    data = np.vstack((spatial.T, np.tile(SEEDS[p][0], (n, 1)).T))
    velocities = np.zeros((8, 16), dtype=np.int64)
    velocities[:6, :6] = np.eye(6, dtype=np.int64)
    velocities[6:, 6:] = tangent.T

    # We vary spatial variables or parameters separately. V,W are at most linear.
    vals = np.array([[pow(j, i, p) for i in range(5)] for j in range(5)])
    coeff = inv(vals, p)[1]
    N = entries(data, p)
    d = np.stack([sum(c*entries((data+j*t[:, None]) % p, p)
                      for j, c in enumerate(coeff)) % p for t in velocities])
    M = N[:, :9].reshape(n, 3, 3)
    P = adjugate(M, p)
    F = (u**6+v**6+Z**2+x**6+y**6+w**6+k*((u**3+u*w*y+v*x*y)*Z
         +u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w)) % p
    assert not ((F-det(M, p)-N[:, 9]*N[:, 10]-N[:, 11]*N[:, 12]) % p).any()

    grad = np.column_stack((P.transpose(0, 2, 1).reshape(n, 9), N[:, [10, 9, 12, 11]]))
    deriv = (grad*d).sum(axis=2) % p
    assert not deriv[[2, 6, 7]].any()
    powers = [np.ones_like(spatial)]
    for _ in range(11):
        powers.append(powers[-1]*spatial % p)
    columns = []
    for i in (0, 1, 3, 4, 5):
        for m in monomials(11, 3+WEIGHTS[i]):
            if m[2] == 0:
                f = deriv[i]
                for j in range(6):
                    f = f*powers[m[j]][:, j] % p
                columns.append(f)
    before = mat(np.column_stack(columns), p).rank()

    dM = d[:, :, :9].reshape(8, n, 3, 3)
    dP = (adjugate((M+dM).reshape(-1, 3, 3), p).reshape(dM.shape)
          - P - adjugate(dM.reshape(-1, 3, 3), p).reshape(dM.shape)) % p
    two = {(i, j): (dM[i] @ dP[j]-dM[j] @ dP[i]) % p for i, j in combinations(range(8), 2)}
    trace = np.zeros(n, dtype=np.int64)
    for I in combinations(range(8), 4):
        f = np.zeros(n, dtype=np.int64)
        for a in combinations(I, 2):
            b = tuple(i for i in I if i not in a)
            f += signs(a+b)*np.trace(two[a] @ two[b], axis1=1, axis2=2)
        J = tuple(i for i in range(8) if i not in I)
        D = d[list(J), :, 9:].transpose(1, 0, 2)
        g = sum((-1)**i*D[:, 0, i]*det(D[:, 1:, [j for j in range(4) if j != i]], p)
                for i in range(4))
        trace += (f % p)*(g % p)*signs(I+J)
    after = mat(np.column_stack(columns+[trace % p]), p).rank()
    assert (before, after) == (806, 807)
    print(p, "gradient and augmented ranks", before, after)


if __name__ == "__main__":
    for prime in SEEDS:
        run(prime)
