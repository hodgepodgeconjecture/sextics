"""Limiting contacts and tangent spaces of conics at Z=infinity.

Use Python 3.10+, NumPy, SymPy and python-flint. Prepared with OpenAI
Codex assistance. All numerical calculations are modulo 1009.
"""

from itertools import combinations, permutations

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly
import numpy as np
import sympy as sp

from cyclic_prym_conics import array, mod, mons, mult, multiplication
from cyclic_prym_plane_covers import Z, a, k, plane, prime as p, reduce_mod, v, x, y
from cyclic_prym_plane_lines import scalar

lam = 4
t = nmod_poly([0, 1], p)
one = t**0


def sextic(x0, v0, y0):
    return x0**6+v0**6+y0**6+lam*(x0*v0*y0)**2


def lines():
    """No degree-two syzygy of the two partials of a line section."""
    ctx = nmod_mpoly_ctx.get(("b", "c", "s"), p)
    b, c, s = ctx.gens()
    R = nmod_mpoly_ctx.get(("b", "c"), p)
    zero = R.constant(0)
    coeffs = [zero]*7
    for (i, j, r), co in sextic(s, b*s+c, 1).terms():
        coeffs[r] = coeffs[r]+R.from_dict({(i, j): int(co)})
    M = []
    for r in range(8):
        M.append([(r+1-i)*coeffs[r+1-i] if 0 <= r-i < 6 else zero
                  for i in range(3)]+
                 [(6-r+i)*coeffs[r-i] if 0 <= r-i < 6 else zero
                  for i in range(3)])
    minors = {(): R.constant(1)}
    for d in range(1, 7):
        minors = {ix: sum((-1)**(j+d-1)*M[i][d-1]*minors[ix[:j]+ix[j+1:]]
                          for j, i in enumerate(ix))
                  for ix in combinations(range(8), d)}
    idx = {(i, j): n for n, (i, j, _) in enumerate(mons(3, 32))}
    rows = []
    for f in minors.values():
        assert f.total_degree() == 24
        for u, w, _ in mons(3, 8):
            row = [0]*len(idx)
            for (i, j), co in f.terms():
                row[idx[i+u, j+w]] = int(co)
            rows.append(row)
    H = nmod_mat(rows, p)
    assert (H.nrows(), H.ncols(), H.rank()) == (1260, 561, 525)
    unit = [0]*len(idx)
    unit[idx[0, 0]] = 1
    assert nmod_mat(rows+[unit], p).rank() == 525
    print("Line sections checked, rank 525 before and after adjoining 1")


def partial(pt, i):
    return 6*pt[i]**5+2*lam*pt[i]*pt[i-1]**2*pt[i-2]**2


def marks():
    # For each point give a path and the coordinate to solve for on the sextic.
    r = -scalar(k)*pow(2*lam, -1, p) % p
    for w in range(p):
        if (1+w**6) % p == 0:
            yield "Y", [w*one, one, t], 0
            yield "V", [w*one, t, one], 0
        if sextic(r, w, 1) % p == 0:
            yield "L", [r+t, w*one, one], 1


def jets(path, index):
    pt = path[:]
    inv = pow(int(partial(pt, index)[0]), -1, p)
    for d in range(1, 12):
        pt[index] -= t**d*(int(sextic(*pt)[d])*inv % p)
    assert all(sextic(*pt)[d] == 0 for d in range(12))
    return [[int((pt[i]*pt[j])[d]) for i in range(3) for j in range(i, 3)]
            for d in range(12)]


def contacts():
    assert (lam**3+27) % p
    points = list(marks())
    assert all(sum(tp == tag for tp, _, _ in points) == 6 for tag in "YVL")
    pts = [tuple(int(f[0]) for f in path) for _, path, _ in points]
    for u, w in permutations(pts, 2):
        assert sum(partial(u, i)*w[i] for i in range(3)) % p
    tables = [jets(path, j) for _, path, j in points]
    survivors = []

    def visit(start, left, rows, chosen):
        if left == 0:
            assert len(chosen) == 2 and all(m == 6 for i, m in chosen)
            i, j = [i for i, m in chosen]
            assert points[i][0] == points[j][0] in "YV"
            assert (pts[i][0]+pts[j][0]) % p == 0
            null, n = nmod_mat(rows, p).nullspace()
            assert n == 1
            co = [int(row[0]) for row in null.tolist()]
            F = tuple(z*pow(co[0], -1, p) % p for z in co)
            assert F[1] == F[2] == F[4] == 0
            B, C = -F[3] % p, -F[5] % p
            assert (lam+3*B*C) % p == 0 and (1+B**3)*(1+C**3) % p == 0
            survivors.append(F)
            return
        for i in range(start, len(points)):
            tag = points[i][0]
            if sum(points[j][0] == tag for j, _ in chosen) == 2:
                continue
            for m in range(4 if tag == "Y" else 2, left+1):
                if left-m == 1:
                    continue
                new = rows+tables[i][:m]
                if nmod_mat(new, p).rank() == 6:
                    break
                visit(i+1, left-m, new, chosen+[(i, m)])

    visit(0, 12, [], [])
    assert len(survivors) == len(set(survivors)) == 6
    print("18 marked points checked, six conics with the required contacts")
    return survivors


def central_matrices():
    """Value and first derivative in e=Z^(-3), using log velocity for 1/Z."""
    e, L, eps = sp.symbols("e L eps")
    vals = {e: 0, L: lam}
    here, first = [], []
    for i, f in enumerate(plane()):
        # Normalize U by eps and W by 27. Dependence on eps is through eps^3.
        g = sp.cancel(f.subs({Z: 1/eps, a: L/k**2})/(27 if i else eps))
        num, den = sp.fraction(g)
        parts = []
        for h in (num, den):
            q = sp.Poly(h, eps)
            assert all(j % 3 == 0 for (j,), c in q.terms())
            parts.append(sum(c*e**(j//3) for (j,), c in q.terms()))
        h = parts[0]/parts[1]
        entries = [h.diff(z) for z in (x, v, y)]+[(1-i)*h+3*e*h.diff(e), h.diff(L)]
        for order, dest in enumerate((here, first)):
            mats = []
            for j, z in enumerate(entries):
                pol = reduce_mod(z.diff(e, order).subs(vals)/(1 if i else y), x, v, y)
                degree = 1+int(j < 3)
                if pol.is_zero:
                    shape = (len(mons(3, degree)), len(mons(3, 4+3*i)))
                    mats.append(np.zeros(shape, dtype=np.int64))
                else:
                    assert pol.total_degree()+degree == 4+3*i
                    mats.append(mult(pol, degree))
            dest.append(np.vstack(mats))
    return np.hstack(here), np.hstack(first)


def kernel(M):
    N, n = mod(M).nullspace()
    return array(N)[:, :n]


def tangents(survivors):
    T, Te = central_matrices()
    mons2 = [x**i*v**j*y**h for i, j, h in mons(3, 2)]
    generators = [multiplication(reduce_mod(m, x, v, y), 1) for m in mons2]
    for F in survivors:
        S = np.vstack([T, sum(c*M for c, M in zip(F, generators, strict=True)) % p])
        assert S.shape == (51, 51) and mod(S).rank() == 46
        A, B = kernel(S.T).T, kernel(S)
        tang = [A[:, 24:] @ M @ B % p for M in generators[1:]]+[A[:, :24] @ Te @ B % p]
        J = np.array(tang).reshape(6, -1)
        assert mod(J).rank() == 5
        assert not np.any((F[3]*J[2]-F[5]*J[4]) % p)
    print("Six central ranks 46, all six tangent matrices of rank 5")


if __name__ == "__main__":
    lines()
    tangents(contacts())
