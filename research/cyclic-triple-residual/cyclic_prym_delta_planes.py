"""Boundary of the discriminant on weighted lines. Prepared with OpenAI Codex assistance."""
from itertools import combinations, product

import numpy as np
from flint import nmod_mat
from cyclic_line_dimension import (ADD, BAR, MUL, NEG, POW, add, interpolate, monomials,
                                    multiply, projective_points, reduce_rows, residuals, total)
from cyclic_prym_root_lines import check_input

SPACE = (0, 1, 3, 4, 5)
R = np.array([20, 15, 0, 15, 12, 23])
S = np.array([22, 18, 0, 3, 3, 9])


def full_rank(forms):
    pos = {m: i for i, m in enumerate(monomials(8, 3))}
    rows = []
    for d, f in forms:
        for shift in monomials(8-d, 3):
            row = np.zeros(len(pos), dtype=int)
            for m, c in f.items():
                row[pos[add(m, shift)]] = int(c)
            rows.append(row)
            rows.append(MUL[5, row])
    a = np.array(rows)
    assert len(pos) == 45
    assert nmod_mat(np.hstack([a % 5, a//5]).tolist(), 5).rank() == 90


def through(p):
    # Representatives of the spatial orthogonal complement modulo the point.
    j = np.flatnonzero(p)[0]
    equations = np.vstack((BAR[p], np.eye(6, dtype=int)[[j, 2]]))
    reduced, pivots = reduce_rows(equations)
    free = sorted(set(range(6))-set(pivots))
    directions = np.eye(6, dtype=int)[free]
    directions[:, pivots] = NEG[reduced[:, free].T]
    assert len(free) == 3 and not multiply(equations, directions.T).any()
    return directions


def zero_lines():
    u = np.array([6, 4, 0, 0, 0, 1])
    basis = np.array([R, S, u])
    assert len(reduce_rows(basis)[1]) == 3
    assert not multiply(BAR[basis[:2]], basis.T).any() and total(POW[6, u]) == 1
    for p in projective_points(R, S):
        directions = through(p)

        def pol(points, i):
            q = multiply(points, directions)
            return [residuals(np.broadcast_to(p, q.shape), q)[i]]

        def norm(points):
            return [total(POW[6, multiply(points, directions)])]

        forms = []
        for i, d in enumerate((2, 3, 4)):
            forms.extend(interpolate(3, d, lambda points: pol(points, i)))
        forms.extend(interpolate(3, 6, norm))
        full_rank(forms)
    print("26 points, rank 45 over the quadratic field in degree eight")


def planes():
    triples = np.array(list(product(range(25), repeat=3)))
    rows = triples[total(POW[6, triples]) == 4]
    assert len(rows) == 3150
    count = 0
    remaining = []
    for f, g in combinations(SPACE, 2):
        free = sorted(set(SPACE)-{f, g})
        left = rows[np.all(rows[:, np.array(free) < f] == 0, axis=1)]
        right = rows[np.all(rows[:, np.array(free) < g] == 0, axis=1)]
        for j in range(0, len(left), 80):
            m = multiply(BAR[left[j:j+80]], right.T)
            i, k = np.nonzero(m == 0)
            if not len(i):
                continue
            p = np.zeros((len(i), 6), dtype=int)
            q = np.zeros_like(p)
            p[:, f] = q[:, g] = 1
            p[:, free] = left[j+i]
            q[:, free] = right[k]
            count += len(i)
            good = ~np.any(residuals(p, q), axis=0)
            remaining.extend(zip(p[good], q[good]))
    assert count == 393876 and len(remaining) == 270
    p, q = map(np.array, zip(*remaining))
    for k, expected in zip(SPACE, (162, 162, 108, 0)):
        # Lift kth free direction to the Hermitian orthogonal complement.
        d = np.zeros_like(p)
        d[:, k] = 1
        f = np.argmax(p != 0, axis=1)
        g = np.argmax(q != 0, axis=1)
        d[np.arange(len(p)), f] = NEG[BAR[p[:, k]]]
        d[np.arange(len(p)), g] = NEG[BAR[q[:, k]]]
        d[(f == k) | (g == k)] = 0
        assert not total(MUL[BAR[p], d]).any() and not total(MUL[BAR[q], d]).any()
        good = np.ones(len(p), dtype=bool)
        for z in (d, ADD[d, p], ADD[d, q]):
            for b in (p, q, ADD[p, q], ADD[p, MUL[2, q]], ADD[p, MUL[3, q]]):
                good &= residuals(z, b)[2] == 0
        p, q = p[good], q[good]
        assert len(p) == expected
    print("393876 isotropic planes of vectors, 270 survive the first test, zero the last")


if __name__ == "__main__":
    check_input()
    zero_lines()
    planes()
