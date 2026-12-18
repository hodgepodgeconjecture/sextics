"""Independent verification by the spatial Jacobian and the full supertrace.

Python 3.10+, NumPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import numpy as np
from flint import nmod_mat

from cyclic_prym_determinant_pair import COEFF, WEIGHTS, inputs, monomials


def matrix(values, p):
    return nmod_mat((values % p).tolist(), p)


def points(p, n):
    # Five spatial coordinates and an initial value of Z = T^3.
    values = []
    seed = 1001
    for _ in range(n*6):
        seed = 48271*seed % 2147483647
        values.append(seed % p)
    return np.array(values, dtype=np.int64).reshape(n, 6)


def signs(indices):
    return (-1)**sum(i > j for i, j in combinations(indices, 2))


def adjugate(A, p):
    a, b, c = A.transpose(1, 0, 2)
    return np.stack((np.cross(b, c), np.cross(c, a), np.cross(a, b)), axis=2) % p


def det(A, p):
    return (A[:, 0]*np.cross(A[:, 1], A[:, 2])).sum(axis=1) % p


def run(p):
    slots = inputs(0)
    n = 840
    points0 = points(p, n)
    coeff = np.array(COEFF, dtype=np.int64)
    directions = np.zeros((6, n, 13), dtype=np.int64)
    entries = np.zeros((n, 13), dtype=np.int64)
    values = []
    for value, (slot, m) in zip(coeff, slots):
        exps = list(m)
        exps[2] //= 3
        a = np.ones(n, dtype=np.int64)
        b = np.zeros((6, n), dtype=np.int64)
        for i, exponent in enumerate(exps):
            for _ in range(exponent):
                b = b*points0[:, i] % p
                b[i] = (b[i]+a) % p
                a = a*points0[:, i] % p
        entries[:, slot] += a*value
        directions[:, :, slot] += b*value
        values.append(a)
    entries %= p
    directions %= p
    M = entries[:, :9].reshape(-1, 3, 3)
    adj = adjugate(M, p)

    def grad():
        return np.column_stack((adj.transpose(0, 2, 1).reshape(n, 9),
                                entries[:, [10, 9, 12, 11]]))

    # Compute the four velocities by evaluating the coefficient differential.
    G = grad()
    Jacobian = matrix(np.column_stack([v*G[:, i] for v, (i, _) in zip(values, slots)]), p)
    assert Jacobian.rank() == 49
    freeze = [next(j for j, (i, _) in enumerate(slots) if i == h)
              for h in (0, 1, 2, 3, 9, 11)]
    J = nmod_mat(Jacobian.tolist() + [
        [int(j == i) for j in range(len(slots))] for i in freeze], p)
    V, r = J.nullspace()
    assert r == 4
    V = np.array(V.transpose().tolist()[:r], dtype=np.int64)
    motions = np.zeros((r, n, 13), dtype=np.int64)
    for j, ((i, _), v) in enumerate(zip(slots, values)):
        motions[:, :, i] += V[:, j, None]*v
    motions %= p

    # Evaluate the forms at F_Z = 0. Derivatives are still taken at fixed Z.
    slope = directions[2]
    lead = int(slope[0, 9]*slope[0, 10]) % p
    assert lead and np.all(slope == slope[0])
    shift = -((G*slope).sum(axis=1) % p)*pow(2*lead, -1, p) % p
    entries[:] = (entries+shift[:, None]*slope) % p
    for j, (i, m) in enumerate(slots):
        if m[2]:
            assert m[2] == 3
            motions[:, :, i] += V[:, j, None]*shift
    motions %= p
    assert not ((grad()*slope).sum(axis=1) % p).any()
    assert not ((grad()*motions).sum(axis=2) % p).any()

    # Form all spatial Jacobian multiples in weight three and degree sixteen.
    spatial = (0, 1, 3, 4, 5)
    gradient = (grad()*directions).sum(axis=2) % p
    powers = [np.ones_like(points0)]
    for _ in range(11):
        powers.append(powers[-1]*points0 % p)
    columns = []
    for i in spatial:
        for m in monomials(11, 3+WEIGHTS[i]):
            if m[2] == 0:
                v = gradient[i]
                for j in spatial:
                    v = v*powers[m[j]][:, j] % p
                columns.append(v)
    basis = [m for m in monomials(16, 3) if not m[2]]
    assert len(basis) == 819 and sum(max(m) < 5 for m in basis) == 13
    before = matrix(np.column_stack(columns), p).rank()
    assert before == 806

    # Compute tr((dM wedge d(adj M))^2) and wedge the four cubic differentials.
    d = np.concatenate((directions, motions), axis=0)
    dM = d[:, :, :9].reshape(10, n, 3, 3)
    dP = (adjugate((M+dM).reshape(-1, 3, 3), p).reshape(dM.shape)
          - adj - adjugate(dM.reshape(-1, 3, 3), p).reshape(dM.shape)) % p
    two = {(i, j): (dM[i] @ dP[j]-dM[j] @ dP[i]) % p
           for i, j in combinations(range(10), 2)}
    four = {}
    for I in combinations(range(10), 4):
        if 2 in I:
            continue
        f = np.zeros(n, dtype=np.int64)
        for a in combinations(I, 2):
            b = tuple(i for i in I if i not in a)
            f += signs(a+b)*np.trace(two[a] @ two[b], axis1=1, axis2=2)
        four[I] = f % p
    cubes = {}
    for a in combinations(range(10), 4):
        if 2 not in a:
            continue
        # Expand the determinant along the row for dZ.
        i = a.index(2)
        sub = d[[j for j in a if j != 2], :, 9:].transpose(1, 0, 2)
        cubes[a] = ((-1)**i*(slope[:, 9]*det(sub[:, :, 1:], p)
                             - slope[:, 10]*det(sub[:, :, [0, 2, 3]], p))) % p
    for a, b in combinations(range(6, 10), 2):
        labels = tuple(range(6))+(a, b)
        f = np.zeros(n, dtype=np.int64)
        for I in combinations(labels, 4):
            if 2 not in I:
                other = tuple(i for i in labels if i not in I)
                f += signs(I+other)*four[I]*cubes[other]
        columns.append(f % p)
    after = matrix(np.column_stack(columns), p).rank()
    assert after == 812
    print(p, "spatial gradient rank", before, "with the six traces", after)


if __name__ == "__main__":
    run(1009)
    run(1013)
