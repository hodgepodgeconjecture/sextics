"""Independence on the whole threefold of weighted lines.

Use Python 3.10 or later with NumPy, SymPy and python-flint.
Prepared with OpenAI Codex assistance.
"""

import numpy as np
import sympy as sp
from flint import nmod_mat

from cyclic_prym_lifted_jets import mons


def test(p):
    k = 5*pow(7, -1, p) % p
    X = sp.symbols("u v x y w")
    u, v, x, y, w = X
    L = k*(u**3+u*y*w+v*x*y)
    M = sum(a**6 for a in X) + k*(u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w)
    D = L**2-4*M
    value = sp.lambdify(X, D, "numpy")
    free = [u, x, w]
    R = [sp.prod(X[i] for i in m) for m in mons(5) if m != (1,)*5]
    Q = [sp.prod(X[i] for i in m) for m in mons(4)]
    d1 = [D.diff(i) for i in free]
    d2 = [g.diff(i) for i in free for g in d1]
    dr = [r.diff(i) for i in free for r in R]
    deg5 = sp.lambdify(X, d1 + R, "numpy")
    deg4 = sp.lambdify(X, d2 + dr + Q, "numpy")

    def inv(a):
        return np.array(nmod_mat(a.tolist(), p).inv().tolist(), dtype=np.int64)

    vand = np.vander(np.arange(7, dtype=np.int64), increasing=True) % p
    i7 = inv(vand)
    i6 = inv(vand[:6, :6])
    i5 = inv(vand[:5, :5])
    roots = np.zeros(p, dtype=np.int64)
    one = roots.copy()
    for i in range(1, p):
        roots[i*i % p] = i
        one[i] = pow(i, -1, p)

    def samples():
        # A permuted list of graph lines, in batches. A square root with
        # nonzero constant term is determined up to sign in degrees 0 to 3.
        assert 9437 % p
        for start in range(0, p**6, 8192):
            n = np.arange(start, min(start+8192, p**6), dtype=np.int64)
            n = (9437*n) % p**6
            a = [(n//p**i % p)[:, None] for i in range(6)]
            t = np.arange(7, dtype=np.int64)
            b = [(a[i]+a[i+1]*t) % p for i in (0, 2, 4)]
            d = (value(b[0], 1, b[1], t, b[2]) % p) @ i7.T % p
            c0 = roots[d[:, 0]]
            r = one[(2*c0) % p]
            c1 = d[:, 1]*r % p
            c2 = (d[:, 2]-c1*c1)*r % p
            c3 = (d[:, 3]-2*c1*c2)*r % p
            good = (c0 != 0) & (c3 != 0)
            for i in np.flatnonzero(good):
                c = np.array([c0[i], c1[i], c2[i], c3[i]])
                if not np.any((np.convolve(c, c)-d[i]) % p):
                    yield (b[0][i], np.ones_like(t), b[1][i], t, b[2][i]), c

    rows = []
    for h, c in samples():
        def ev(f, n):
            # Binary forms become polynomials in t, evaluated on 0,...,n-1.
            z = f(*[a[:n] for a in h])
            return np.stack(np.broadcast_arrays(*z), axis=1) % p

        block = i6 @ ev(deg5, 6) % p
        a = np.column_stack([np.pad(c, (j, 2-j)) for j in range(3)])
        jac = np.column_stack([block[:, :3], -2*a]) % p
        if not nmod_mat(jac.tolist(), p).det():
            continue
        sol = -inv(jac) @ block[:, 3:] % p
        assert not np.any((jac @ sol + block[:, 3:]) % p)
        z, du = sol[:3], sol[3:]
        h4 = ev(deg4, 5)
        g = h4[:, :9].reshape(5, 3, 3)
        b = h4[:, 9:75].reshape(5, 3, 22)
        lin = vand[:5, :3] @ du % p
        # Symmetric matrix for the quadratic in R.
        cross = z.T @ b
        term = (z.T @ g @ z + cross + cross.transpose(0, 2, 1))*one[2]
        term -= lin[:, :, None]*lin[:, None, :]
        i, j = np.triu_indices(22)
        m = i5 @ np.column_stack([term[:, i, j], h4[:, 75:]]) % p
        for a in (1, 0):
            m[a:a+4] -= np.outer(c, m[a+3])*one[c[3]]
            m %= p
        assert not np.any(m[3:])
        rows.extend(m[:3].tolist())
        if len(rows) == 450:
            break
    rank = nmod_mat(rows, p).rank()
    assert len(rows) == 450 and rank == 268
    print("Prime", p, "rows", len(rows), "rank", rank)


if __name__ == "__main__":
    for prime in (13, 17):
        test(prime)
