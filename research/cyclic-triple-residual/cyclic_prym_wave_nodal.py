"""Moving contributions at all 37 critical values of the elliptic pencil.

Python 3.10+, python-flint 0.9, NumPy, SymPy. Prepared with OpenAI Codex assistance.
"""

from cyclic_prym_wave_series import level_free, plane
from cyclic_prym_wave_transport import I, J, Iz, Ia, Jz, Ja, common, r, u, x, p, inv
from flint import nmod_poly, nmod_mat
import numpy as np


def uni(f):
    return nmod_poly([int(f[0, 0, j]) for j in range(f.degrees()[2] + 1)], p)


def mat(M):
    return nmod_mat(M.tolist(), p)


def arr(M):
    return np.array(M.tolist(), dtype=np.int64)


def monic(f):
    return f * inv(f[f.degree()])


X = nmod_poly([0, 1], p)


def entry(f):
    return nmod_poly([int(f)], p)


def critical(I=I, J=J, common=common):
    H = [2 * I * J.derivative(i) - 3 * I.derivative(i) * J for i in (1, 2)]
    R = uni(H[0].resultant(H[1], 1))
    assert R.degree() == 49 and R.gcd(R.derivative()) == 1 and R % uni(common) == 0
    f = monic(R // uni(common))
    assert f.degree() == 37
    return H, f


def quotient(H, f, I=I, J=J, Iz=Iz, Jz=Jz, Ia=Ia, Ja=Ja):
    N = f.degree()

    def iv(h):
        c, z, _ = h.xgcd(f)
        assert c == 1
        return z % f

    def div(A, B):
        x = iv(B[-1])
        while len(A) >= len(B):
            r = (A[-1] * x) % f
            for j in range(len(B)):
                A[-j - 1] -= B[-j - 1] * r
                A[-j - 1] %= f
            while A and A[-1] == 0:
                A.pop()
        return A

    def coeffs(h):
        return [
            uni(sum((int(c) * x**m for (_, l, m), c in h.terms() if l == k), 0 * r)) % f
            for k in range(h.degrees()[1] + 1)
        ]

    a, b = map(coeffs, H)
    while b:
        a, b = b, div(a, b)
    assert len(a) == 2
    U = -a[0] * iv(a[1]) % f

    def ev(h):
        return sum((int(c) * U**l * X**m for (_, l, m), c in h.terms()), entry(0)) % f

    assert all(ev(h) == 0 for h in H)
    i, j = ev(I), ev(J)
    lam = (4 - j * j * iv(i) ** 3) % f
    lz, la = [
        ((3 * j * ev(i0) - 2 * i * ev(j0)) * j * iv(i) ** 4) % f
        for i0, j0 in ((Iz, Jz), (Ia, Ja))
    ]
    assert iv(lam * (lam - 4))

    def rep(h):
        # Matrix of multiplication in the power basis.
        q = h % f
        c = []
        for l in range(N):
            c.append([int(q[i]) for i in range(N)])
            q = q * X % f
        return np.array(c, dtype=np.int64).T

    L = mat(rep(lam))
    assert L.charpoly().gcd(L.charpoly().derivative()) == 1
    return U, ev, rep, lam, lz, la


def build(H, f):
    U, ev, rep, L, lz, la = quotient(H, f)
    n = f.degree()
    E = np.eye(56, dtype=np.int64)
    T, _, ind = level_free()
    M = arr(T)

    def rows(i, deg):
        if i == 2:
            return E[:15]
        if i == 6:
            return E[15:25]
        if i == 12:
            return E[25:35]
        if i == 13:
            return E[35:]
        return M[[ind[i, h] for h in plane(deg)]]

    def pad(a, n):
        return np.pad(a, ((0, n - len(a)), (0, 0)))

    def scalar(f, m):
        return np.kron(m, rep(f))

    h = entry(1)
    F = (
        scalar(lz, pad(rows(2, 4), 21))
        + scalar(la, pad(rows(3, 4), 21))
        - 2 * scalar(L, rows(10, 5))
        + 2 * scalar(h, rows(13, 5))
    )
    G = (
        scalar(lz, rows(6, 3))
        + scalar(la, rows(7, 3))
        - 3 * scalar(4 - L, rows(12, 3))
        - 3 * scalar((4 - L) * L, pad(rows(9, 1), 10))
    )

    def node(y, w):
        def value(v, b):
            return np.hstack([rep(v * U**j * X**k) for _, j, k in plane(b)])

        return value(ev(J), 4) @ scalar(h, rows(y, 4)) + value(ev(I) ** 2, 3) @ scalar(
            h, rows(w, 3)
        )

    total = np.vstack([F, G]) % p
    A = mat(total[n:, 26 * n :])
    V = mat(-total[n:, : 26 * n])
    R = A.solve(V)
    assert A.nrows() == 1110
    Y = np.vstack([np.eye(n * 26, dtype=np.int64), arr(R)])
    assert mat(total) * mat(Y) == nmod_mat(31 * n, 26 * n, p)
    movement = np.vstack([rows(3, 4), rows(7, 3)])
    N = mat(scalar(h, movement)) * mat(Y)
    tr = np.array([[np.trace(rep(X**i)) for i in range(n)]]) % p
    O = mat(np.kron(np.eye(31, dtype=np.int64), tr)) * mat(Y[25 * n :])
    E = mat(np.vstack([node(2, 6), node(3, 7)]) % p) * mat(Y)
    # The last 37 parameters are the constant monomial of the output A
    # in the 37-dimensional algebra. They control the literal output.
    assert mat(arr(O)[:, 25 * n :]).rank() == 31
    assert mat(arr(E)[n:, 25 * n :]).rank() == n
    # Multiplying by 1/level before tracing supplies the mean lower terms.
    C0 = mat(movement[:, :25])
    D0 = mat(movement[:, 25:])
    tr25 = mat(np.kron(np.eye(25, dtype=np.int64), tr))
    ztrace = mat(np.hstack([arr(tr25), np.zeros((25, n), dtype=np.int64)]))
    assert tr25 * N == C0 * ztrace + D0 * O
    weighted = mat(tr) * mat(rep(L)).inv()
    W = mat(np.kron(np.eye(31, dtype=np.int64), arr(weighted))) * mat(Y[25 * n :])
    B0 = mat(np.vstack([-5 * inv(3) * arr(W)[10:25], 10 * arr(W)[:10]]))
    # Project the logarithmic inputs to regular ones by imposing both evaluations.
    M = arr(E)
    z0 = mat(np.hstack([M[:, :n], M[:, 25 * n :]])).solve(mat(-M[:, n : 25 * n]))
    R = mat(np.vstack([arr(z0)[:n], np.eye(24 * n, dtype=np.int64), arr(z0)[n:]]))
    assert E * R == nmod_mat(2 * n, 24 * n, p)
    return N, O, mat(arr(N * R)[n:]), O * R, C0, tr25, B0, D0


def Gmat():
    grad = [(i.derivative(j), v.derivative(j)) for i, v in [(I, J)] for j in (1, 2)]
    grad += [
        tuple(m * a - u * a.derivative(1) - x * a.derivative(2) for m, a in [(4, I), (6, J)])
    ]
    return nmod_mat([[q[k][m] for k, d in enumerate((3, 5)) for m in plane(d)] for q in grad], p)


def piv(M):
    return [next(i for i, c in enumerate(b) if c) for b in M.rref()[0].tolist() if any(b)]


def drop_controls(N, O, q, e):
    N0 = arr(N)
    O0 = arr(O)
    b = O.nrows()
    V = piv(mat(O0[:, q:]))
    assert len(V) == b
    I = [q + i for i in V]
    H = [q + i for i in range(e) if i not in V]
    F = mat(N0[:, I]) * mat(O0[:, I]).inv()
    C = mat(N0[:, :q]) - F * mat(O0[:, :q])
    D = mat(N0[:, H]) - F * mat(O0[:, H])
    return C, D


def test_regular(C, R, proj):
    # Highest derivatives of the 28 outputs, then just the scalar [u^3]A.
    S = proj * R
    A = []
    for j in range(32):
        A += S.tolist()
        S = S * C
        if j in (0, 30, 31):
            rank = nmod_mat(A, p).rank()
            assert rank == min(28 * (j + 1), 888)
            print("Regular weights, order", j, "symbol rank", rank)
    t = nmod_mat([R.tolist()[9]], p)
    y = []
    for _ in range(888):
        y += t.tolist()
        t = t * C
    det = int(nmod_mat(y, p).det())
    assert det == 483
    print("Regular weights, order 887 scalar determinant", det)


def test_filtered(N, O, C0, tr25, B0, D0, proj):
    assert D0 * Gmat().transpose() == nmod_mat(25, 3, p)
    n = 37
    # Of the 925 inputs, drop each constant in the power basis to
    # obtain coordinates on the trace kernel. E reinserts that term.
    J = arr(tr25)
    R = [i for i in range(925) if i % n]
    E = np.zeros((925, 900), dtype=np.int64)
    E[R] = np.eye(900, dtype=np.int64)
    E[::n] = (-J[:, R] * inv(n)) % p
    assert tr25 * mat(E) == nmod_mat(25, 900, p)
    M = mat(np.vstack([arr(B0), arr(N)[R]]))
    A, B = drop_controls(M, proj * O, 925, n)
    # A still takes all f inputs. Restrict to the trace kernel.
    L = arr(A * mat(E))
    block = np.vstack([arr(C0), np.zeros((900, 25), dtype=np.int64)])
    T = mat(np.hstack([block, L]))
    assert B.ncols() == 9
    cols = []
    for i in range(103):
        cols.append(arr(B))
        B = T * B
        if i in (101, 102):
            rank = mat(np.hstack(cols)).rank()
            assert rank == min(925, 9 * (i + 1))
            print("Filtered order", i + 1, "rank", rank)


if __name__ == "__main__":
    N, O, C, R, C0, tr25, B0, D0 = build(*critical())
    print("37 levels. Logarithmic output rank 31, regular inputs", C.nrows())
    grad = Gmat()
    assert grad.rank() == 3
    proj = nmod_mat(grad.nullspace()[0].transpose().tolist()[:28], p)
    assert proj.rank() == 28 and proj * grad.transpose() == nmod_mat(28, 3, p)
    test_regular(C, R, proj)
    test_filtered(N, O, C0, tr25, B0, D0, proj)
