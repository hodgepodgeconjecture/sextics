"""First motions on the mixed cone and the second correction.

Python 3.10+, python-flint 0.9 and NumPy. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations, combinations_with_replacement

import numpy as np

from cyclic_prym_cone import FIRST, SECOND, SEEDS, inv, mat
from cyclic_prym_determinant_pair import monomials


def rank(X, p):
    return mat(X, p).rank()


def kernel(X, p):
    K, n = mat(X, p).nullspace()
    return np.array(K.tolist(), dtype=np.int64)[:, :n]


def pivots(X, p):
    M, r = mat(X, p).rref()
    return np.array(M.tolist(), dtype=bool)[:r].argmax(axis=1)


def solve(X, p):
    """Partial inverse and cokernel projection, using coordinate splittings."""
    i = pivots(X, p)
    j = pivots(X[:, i].T, p)
    Z = np.zeros(X.T.shape, dtype=np.int64)
    Z[np.ix_(i, j)] = inv(X[np.ix_(j, i)], p)
    W = np.eye(len(X), dtype=np.int64) - X @ Z
    return Z, np.delete(W, j, axis=0) % p


def basis(d):
    return [tuple(m.count(i) for i in range(3))
            for m in combinations_with_replacement(range(3), d)]


def evaluate(terms, coords, p):
    columns = []
    for m in terms:
        z = np.ones_like(coords[0])
        for n, w in zip(m, coords, strict=True):
            for _ in range(n):
                z = z*w % p
        columns.append(z)
    return np.column_stack(columns)


LABELS = [(v, (u+2*w)//3, (2*u+w)//3, x, y)
          for u, v, t, x, y, w in monomials(6, 3) if t == 2 and max(u, v, x, y, w) < 5]


# Each line gives G and the accelerations for slopes (1,0), (0,1), (1,1).
LIFTS = {
    37: ([24, 31, 34, 5, 21, 13, 24, 22, 17, 5, 35, 1, 7, 4, 24],
         [(36, 19), (22, 6), (12, 15)]),
    61: ([42, 56, 52, 46, 30, 31, 40, 29, 59, 55, 53, 33, 20, 23, 39],
         [(31, 26), (16, 59), (29, 34)])
}


class MixedCone:
    def __init__(self, p):
        self.p = p
        self.k = 5*pow(7, -1, p) % p
        self.points = np.array([(1, i, d-i) for d in range(7) for i in range(d+1)])
        self.B = [evaluate(basis(d), self.points.T, p) for d in range(7)]
        self.reduce = [solve(b, p)[0] for b in self.B]
        for B, R in zip(self.B, self.reduce):
            assert np.array_equal(R @ B % p, np.eye(len(R)))
        self.interpolate = inv(np.vander(np.arange(7), increasing=True), p)
        (a, r, s, u0, u1, u2, l0, l1, m0, m1), A, B = SEEDS[p]
        self.c = np.array([a, 0, 0, 0, r, s,
                           1, 0, 0, u0, u1, u2, 0, 0, 0, 0,
                           0, l0, l1, 0, 0, 0, *A, 0, m0, m1, 0, 0, 0, *B])
        assert (len(FIRST), len(SECOND), len(LABELS)) == (22, 15, 13)
        assert FIRST[0] == (2, 1, 2, 0, 0)
        self.init_matrices()

    def data(self, c):
        B, p, k = self.B, self.p, self.k
        v, x, y = self.points.T
        V, W = (c[:6].reshape(2, 3) @ B[1].T) % p
        D, f, g = (c[6:].reshape(3, 10) @ B[3].T) % p
        L = (V*W**2+V*W*y+v*x*y) % p
        h = k*k*pow(2, -1, p) % p
        CV = (4*V**3*W**2+2*V*W**4+k*(W**2*v*x*y+2*V*W**2*x*y+W*v*y**3)
              - h*L*(W**2+W*y)) % p
        CW = (2*V**4*W+4*V**2*W**3+k*(2*V*W*v*x*y+2*V**2*W*x*y+V*v*y**3)
              - h*L*(2*V*W+V*y)) % p
        j = []
        for i in range(3):
            cols = [U[:, None]*B[d-i] for d, U in zip((1, 1, 3, 3, 3),
                                                     (-CV, -CW, 2*D, g, f)) if d >= i]
            j.append(self.reduce[6-i] @ np.column_stack(cols) % p)
        coords = v, V, W, x, y
        for d, terms in [(5, FIRST), (4, SECOND), (4, LABELS)]:
            j.append(self.reduce[d] @ evaluate(terms, coords, p) % p)
        return j

    def residual(self, z):
        c, e = z[:36], z[36:]
        p, k, B = self.p, self.k, self.B
        v, x, y = self.points.T
        t = np.arange(7)[:, None]
        V, W = (c[:6].reshape(2, 3) @ B[1].T) % p
        V, W = (V+t*e[0]) % p, (W+t*e[1]) % p
        D, f, g = [(a+t*b) % p for a, b in zip(c[6:].reshape(3, 10) @ B[3].T,
                                                e[2:].reshape(3, 6) @ B[2].T)]
        L = (V*W**2+V*W*y+v*x*y) % p
        C = (V**4*W**2+V**2*W**4+v**6+x**6+y**6
             + k*(V*W**2*v*x*y+V**2*W**2*x*y+V*W*v*y**3)
             - k*k*pow(4, -1, p)*L**2) % p
        # H = v^2 V W^2
        r = self.interpolate @ ((C+t*v**2*V*W**2-D**2-f*g) % p) % p
        return [self.reduce[6-i] @ r[i] % p for i in range(3)]

    def init_matrices(self):
        c, p = self.c, self.p
        J0, J1, J2, H, G, W = self.data(c)
        self.J = J0, J1, J2
        self.G, self.W = G, W
        assert [rank(M, p) for M in (J0, J0[:, 6:], J1, J2)] == [28, 27, 20, 9]
        # No common projective zero of the ternary cubics.
        points7 = np.array([(1, i, d-i) for d in range(8) for i in range(d+1)])
        cubics = evaluate(basis(3), points7.T, p) @ c[6:].reshape(3, 10).T % p
        quartics = evaluate(basis(4), points7.T, p)
        assert rank(np.column_stack([u[:, None]*quartics for u in cubics.T]), p) == 36
        K = kernel(J0, p)
        self.K = K[:, pivots(K[:6], p)]
        assert self.K.shape == (36, 5)
        self.inv1, Q = solve(J1, p)
        assert not (Q @ H % p).any()
        N = self.inv1 @ H % p
        self.z = np.concatenate([c, N[:, 0]])
        assert not any(a.any() for a in self.residual(self.z)[:2])
        d = []
        for h in self.K.T:
            dJ, dH = self.dd(c, h, (1, 3))
            d.append((dH-dJ @ N) % p)
        d = np.stack(d)
        S = (Q @ d).reshape(5, -1) % p
        assert rank(S, p) == 3
        self.S = S
        U = kernel(S[:, :1].T, p)
        self.T = np.vstack((self.K, self.inv1 @ d[:, :, 0].T)) @ U % p
        assert self.T.shape == (56, 4)
        self.inv2, self.Q = solve(J2, p)

    def dd(self, c, h, indices):
        values = [self.data((c+j*h) % self.p) for j in range(7)]
        return [sum(a*L[i] for a, L in zip(self.interpolate[1], values)) % self.p
                for i in indices]

    def check(self):
        p, T, J = self.p, self.T, self.J
        V, W = T[:6].T.reshape(4, 2, 3).transpose(1, 0, 2) @ self.B[1].T % p
        pairs = list(combinations(range(4), 2))
        E = np.column_stack([V[a]*W[b]-V[b]*W[a] for a, b in pairs]) % p
        assert rank(E, p) == 6
        assert not T[[1, 2, 3], :2].any() and not T[[0, 4, 5], 2:].any()
        for i in (2, 3):
            A, B, C = self.dd(self.c, T[:36, i], (2, 4, 5))
            for X, Y, r in [(self.G, B, 4), (self.W, C, 2)]:
                M = np.column_stack([J[2], X])
                dM = np.column_stack([A, Y])
                assert rank(M, p) == 9+r
                assert rank(kernel(M.T, p).T @ dM @ kernel(M, p), p) == 6-r
        # Pair by multiplication into the socle. Both same-sign pairs survive.
        L = kernel(J[0][:, 6:].T, p).T @ self.reduce[6] % p
        trace = (self.B[4] @ self.W).T @ np.diagflat(L) @ E % p
        assert rank(trace, p) == 2
        assert [a for a, v in zip(pairs, trace.T) if v.any()] == [(0, 1), (2, 3)]
        print(p, "first gradient", self.S[:, 0], "wedge and mixed ranks 6")

    def obs(self, z):
        r0, r1, r2 = self.residual(z)
        _, _, J2, _, G, _ = self.data(z[:36])
        return np.r_[r0, r1], np.column_stack((r2, G)), J2

    def jets(self, h):
        # Polynomial degree at most six along any straight line in the 56 variables.
        cols = [self.obs((self.z+j*h) % self.p) for j in range(7)]
        return tuple((self.interpolate @ np.stack(v).reshape(7, -1)).reshape(
            7, *v[0].shape) % self.p for v in zip(*cols))

    def lift(self):
        p = self.p
        A = -np.vstack([self.jets(h)[0][1] for h in np.eye(56, dtype=np.int64)]).T % p
        assert rank(A, p) == 49 and not (A @ self.T % p).any()
        sol, _ = solve(A, p)
        r, R, J2 = self.obs(self.z)
        assert not r.any()
        D0 = self.inv2 @ R % p
        M0 = self.Q @ R % p

        def jet(h):
            # First lift the straight motion through order two in the
            # first 49 equations. Eliminate the nine second corrections.
            a, b, c = self.jets(h)
            assert not a[1].any()
            b1 = (b[1]-c[1] @ D0) % p
            d, e, f = self.jets(sol @ a[2] % p)
            assert not ((a[2]+d[1]) % p).any()
            b2 = (b[2]+e[1]-(c[2]+f[1]) @ D0-c[1] @ self.inv2 @ b1) % p
            return self.Q @ b1 % p, self.Q @ b2 % p

        T = self.T
        J, L = zip(*[jet(h) for h in [*T.T, T[:, 2]+T[:, 3]]])
        # Coefficients on (1,G). The six remaining rows are odd, odd, then even.
        assert np.array_equal(np.delete(np.arange(15), pivots(J2.T, p)),
                              [8, 9, 11, 12, 13, 14])
        assert not np.stack([M0, *J[:2], *L[2:]])[:, :2].any()
        assert not np.stack(J[2:])[:, 2:].any()
        M = np.vstack([M0[2:], J[2][:2], J[3][:2]]) % p
        assert rank(M[:, 1:], p) == 8
        G, acc = LIFTS[p]
        g = np.array([1, *G])
        Z = np.column_stack([U[2:] @ g for U in J[:2]]) % p
        assert rank(Z, p) == 2
        N = np.vstack([U[2:]+a*J[0][2:]+b*J[1][2:]
                       for U, (a, b) in zip(L[2:], acc)]) % p
        assert not (np.vstack([M, N]) @ g % p).any()
        extra = np.kron(np.eye(3, dtype=np.int64), Z)
        jac = np.column_stack((np.vstack([M, N])[:, 1:], np.pad(extra, ((8, 0), (0, 0)))))
        assert rank(jac, p) == 20
        print(p, "lift ranks 8 2 20")
        self.third(g, acc, sol)

    def third(self, g, acc, sol):
        """Odd residuals in degree three on the specified graph."""
        p = self.p
        z = np.r_[self.z, self.inv2 @ self.obs(self.z)[1] @ g % p]
        interpolate = inv(np.vander(np.arange(13), increasing=True) % p, p)

        def res(u):
            r, R, J = self.obs(u[:56])
            return np.r_[r, (R @ g-J @ u[56:]) % p]

        def jet(h):
            return self.interpolate @ np.stack([res((z+j*h) % p) for j in range(7)]) % p

        A = -np.stack([jet(h)[1] for h in np.eye(65, dtype=np.int64)]).T % p
        B = A[49:, :56]
        T = np.vstack([self.T, -self.inv2 @ B @ self.T % p])
        a, b, c = np.array(acc)

        def direction(i, j):
            h = (i*T[:, 2]+j*T[:, 3]) % p
            assert not (A @ h % p).any()
            r2 = jet(h)[2]
            q = a*i*i+b*j*j+(c-a-b)*i*j
            y = (sol @ r2[:49]+self.T[:, :2] @ q) % p
            u = np.r_[y, self.inv2 @ (r2[49:]-B @ y) % p]
            assert not ((A @ u-r2) % p).any()
            vals = np.stack([res((z+n*h+n*n*u) % p) for n in range(13)])
            r3 = interpolate[3] @ vals % p
            v = self.Q @ (r3[49:]-B @ sol @ r3[:49]) % p
            assert not v[2:].any()
            return v[:2]

        M = np.stack([direction(1, j) for j in range(4)])
        cubics = (inv(np.vander(np.arange(4), increasing=True), p) @ M % p).T
        assert np.array_equal(direction(0, 1), cubics[:, -1])
        syl = np.stack([np.pad(u, (i, 2-i)) for i in range(3) for u in cubics])
        det = int(mat(syl, p).det())
        assert det == {37: 9, 61: 2}[p]
        print(p, "odd cubics", cubics.tolist(), "determinant", det)


if __name__ == "__main__":
    for prime in SEEDS:
        model = MixedCone(prime)
        model.check()
        model.lift()
