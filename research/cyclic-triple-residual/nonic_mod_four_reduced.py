"""Build deeper modulo-four borders on the free coordinates of an invertible Jacobian minor."""

import time
from functools import lru_cache
import numpy as np
from nonic_mod_four_border import bits, add, negative, act, LiftedEchelon
from nonic_three_factor_lifts import echelon


def scale(z, c):
    if c == 0:
        return 0, 0
    if c == 2:
        return 0, z[0]
    if c == 3:
        return negative(z)
    return z


def inverse(A):
    """Invert a matrix with odd determinant over Z/4."""
    n = len(A)
    r = np.column_stack((A, np.eye(n, dtype=int))).astype(int)
    for j in range(n):
        i = j + int(np.flatnonzero(r[j:, j] % 2)[0])
        r[[i, j]] = r[[j, i]]
        r[j] *= r[j, j] % 4
        r %= 4
        for i in range(n):
            if i != j:
                r[i] = (r[i] - r[i, j] * r[j]) % 4
    return r[:, n:]


def prep(F, n):
    """Choose the invertible minor at the residue point."""
    J = np.array([[dict(r).get((i,), 0) % 2 for i in range(n)] for r in F], np.uint8)
    _, dep = echelon(J)
    _, sel = echelon(J[:, dep].T)
    free = [i for i in range(n) if i not in dep]
    return dep, sel, free


def reduced_border(F, n, D):
    """Return the same sequence of dimensions as the ambient border after implicit substitution."""
    history = []
    dep, sel, free = prep(F, n)
    k = len(free)
    t0 = time.monotonic()
    # Shift the dependent center by two where needed. All implicit-series constants then vanish.
    J = np.array([[dict(F[j]).get((i,), 0) for i in dep] for j in sel], int)
    sh = (inverse(J) @ np.array([dict(F[j]).get((), 0) // 2 for j in sel])) % 2 if dep else []
    shift = {i for i, b in zip(dep, sh) if b}
    adjusted = []
    for row in F:
        R = dict(row)
        for m, v in row:
            if v % 2:
                for a, i in enumerate(m):
                    if i in shift:
                        q = m[:a] + m[a + 1 :]
                        R[q] = (R.get(q, 0) + 2) % 4
        adjusted.append([(m, v) for m, v in R.items() if v])
    F = adjusted
    assert all(not dict(F[j]).get((), 0) for j in sel)
    level = []
    basis = [()]
    parent = [None]
    even = []
    prev = 0
    for d in range(D + 1):
        if not d:
            b = LiftedEchelon()
            for eq in F:
                c = dict(eq).get((), 0)
                b.insert(c % 2, c // 2)
            U, even, s = b.finish(1)
            level.append([[] for i in range(n)])
            assert s == 1
            prev = 2 - len(even)
            history.append((s, s - len(even)))
            continue
        s = len(basis)
        mons = {(): 0}
        parents = [None]
        idx = []
        # Deduplicate identical monomials across the free-coordinate blocks.
        for a in range(k):
            ids = []
            for j, m in enumerate(basis):
                mm = tuple(sorted(m + (a,)))
                if mm not in mons:
                    mons[mm] = len(mons)
                    parents.append((a, j))
                ids.append(mons[mm])
            idx.append(ids)
        widths = len(mons)

        def shift_plane(a, w):
            ans = 0
            I = idx[a]
            for j in bits(w):
                ans ^= 1 << I[j]
            return ans

        def mul_free(a, v):
            return shift_plane(a, v[0]), shift_plane(a, v[1])

        b = LiftedEchelon()
        for a in range(k):
            for e in even:
                b.insert(0, shift_plane(a, e))
        if d >= 2:
            for a in range(k):
                for h in range(a):
                    for u, v in zip(level[-1][free[h]], level[-1][free[a]]):
                        l = mul_free(a, u)
                        r = mul_free(h, v)
                        if l != r:
                            b.insert(*add(l, negative(r)))
        # Each old nonconstant basis vector has a known expression t_a*monomial.
        Z = [None] * n
        for a, i in enumerate(free):
            Z[i] = [(1 << j, 0) for j in idx[a]]
        for i in dep:
            Z[i] = [(0, 0)] + [mul_free(a, level[-1][i][j]) for a, j in parent[1:]]

        @lru_cache(None)
        def ev(m, h):
            if not m:
                return 1, 0
            if len(m) > h:
                return 0, 0
            return act(level[h][m[0]], ev(m[1:], h - 1))

        @lru_cache(None)
        def raw(m):
            if not m:
                return (1, 0), -1, 0
            i = m[0]
            v = ev(m[1:], d - 1)
            depindex = dep.index(i) if i in dep else -1
            return act(Z[i], v), depindex, ((v[0] & 1) + 2 * (v[1] & 1)) if depindex != -1 else 0

        R = []
        C = np.zeros((len(F), len(dep)), int)
        for j, row in enumerate(F):
            z = (0, 0)
            for m, c in row:
                if len(m) > d:
                    continue
                v, i, w = raw(m)
                if w:
                    C[j, i] += c * w
                z = add(z, scale(v, c))
            R.append(z)
        C %= 4
        inv = inverse(C[sel]) if dep else []
        Y = []
        for r in inv:
            z = (0, 0)
            for j, v in zip(sel, r):
                z = add(z, scale(R[j], (-v) % 4))
            Y.append(z)
        for i, y in zip(dep, Y):
            Z[i][0] = y
        for j, z in enumerate(R):
            for i in np.flatnonzero(C[j]):
                z = add(z, scale(Y[i], C[j, i]))
            b.insert(*z)
        U, even, s = b.finish(widths)
        a = s - len(even)
        length = s + a
        keep = [j for j in range(widths) if j not in b.unit]
        ml = list(mons)
        basis = [ml[j] for j in keep]
        parent = [parents[j] for j in keep]
        level.append([[act(U, v) for v in row] for row in Z])
        ev.cache_clear()
        raw.cache_clear()
        print(
            "d",
            d,
            "mod2",
            s,
            "2-layer",
            a,
            "length",
            length,
            "width",
            widths,
            "seconds",
            round(time.monotonic() - t0, 1),
            flush=True,
        )
        history.append((s, a))
        if d > 4:
            level[d - 5] = None
        if length == prev:
            return history
        prev = length
    return history
