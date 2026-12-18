"""Jet test for closedness with a prescribed trace for each cube root.

Use Python 3.10+ and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""
from flint import nmod_mat, nmod_mpoly_ctx


def build(p, X0, R0, order=7):
    """Return the algebraic equations and order-zero terms of closedness."""
    C = nmod_mpoly_ctx.get(('s', 'r', 'd'), p)
    s, r, d = C.gens()

    # One extra order for differentiating the coefficients.
    def tr(v):
        return C.from_dict({(i, j, k): x for (i, j, k), x in v.to_dict().items() if i + j <= order + 1})

    def cf(v, b):
        return C.from_dict({(i, j, 0): x for (i, j, k), x in v.to_dict().items() if k == b})

    def inv(v):
        a = pow(int(v(0, 0, 0)), -1, p)
        u = a + 0 * s
        j = 0
        while 2 ** j < order + 2:
            u = tr(u * tr(2 - tr(v * u)))
            j += 1
        assert tr(v * u) == 1
        return u

    x, rho = (X0 + s, R0 + r)
    k = 5 * pow(7, -1, p) % p
    z = inv(rho ** 3)
    w = tr(z * z - 4)
    B = tr((1 + 2 * k * inv(w)) * x)
    M = k * x - 3 * z * d
    a = tr(k * k * x * x * inv(w) + 3 * rho * z * d * d)
    E = tr(1 + x ** 6 + 2 * z * d ** 3)
    K = tr(k - 2 * B * M)
    D = tr(a + tr(B ** 2) * M - k * B)
    f = tr(k * k - 4 * M * a)
    l = tr(k * k * w * D + (k * k + w) * f)
    u3 = inv(cf(f, 3))
    assert D.degrees()[2] == 2

    def div(v, g, il):
        zz = 0 * d
        for i in range(max(-1, v.degrees()[2] - 3), -1, -1):
            q = tr(cf(v, i + 3) * il) * d ** i
            zz += q
            v -= tr(g * q)
        assert v.degrees()[2] < 3
        return (zz, v)

    def vect(v):
        return [cf(v, i) for i in range(3)]

    def mul(a, b, c):
        return tr(tr(a * b) * c)

    def cross(u, v):
        return [tr(u[i] * v[j] - u[j] * v[i]) for i, j in [(1, 2), (2, 0), (0, 1)]]

    def dot(u, v):
        return tr(sum((a * b for a, b in zip(u, v))))

    def trace_at(h):
        """Take the last component after division by D^2 modulo a cubic."""
        q = f - 4 * h * D
        a, b, c = [vect(div(tr(D * D) * d ** i, q, u3)[1]) for i in range(3)]
        j = cross(a, b)
        b0 = tr(inv(dot(j, c)) * u3)
        return lambda num: tr(dot(j, vect(div(num, q, u3)[1])) * b0)

    tf = [trace_at(0), trace_at(1)]
    iu, iv, iz, iw = [inv(cf(l, 3)), inv(cf(E, 3)), inv(z), inv(w)]
    matrix = []
    for a, cnt in enumerate([4, 4, 6]):
        for i in range(cnt):

            def velocity(poly):
                return poly.derivative(a) * d ** i

            fs, fr = div(velocity(f), f, u3)
            ls, lr = div(velocity(l), l, iu)
            es, er = div(velocity(E), E, iv)
            num = tr(mul(K, es + 2 * tr(velocity(z) * iz), D) + 3 * K * velocity(D) - 6 * velocity(K) * D)
            close = 6 * (i * d ** (i - 1) if a == 2 and i else 0 * d) - 10 * tr(velocity(w) * iw) - 4 * fs - 5 * ls - es
            assert not cf(close, 4)
            col = vect(fr) + vect(lr) + vect(er) + [F(num) for F in tf] + [cf(close, b) for b in range(4)]
            matrix.append(col)
    target = tr(w * w * z)
    # Last column includes the two prescribed evaluations with a common scalar.
    matrix.append([0 * d] * 9 + [target, target] + [0 * d] * 4)
    return matrix


def jets(p, x, r, N=7):
    """Use order N for tangency and trace, N-1 for closedness."""
    vals = build(p, x, r, N)
    mons = [(i, j - i) for j in range(N + 1) for i in range(j + 1)]
    A = 11 * len(mons)
    B = 4 * (len(mons) - N - 1)
    n = 14 * len(mons) + 1
    m = [[0] * n for _ in range(A + B)]
    rows = {(i, j): k for k, (i, j) in enumerate(mons)}
    for v, col in enumerate(vals):
        for h, f in enumerate(col):
            for (i, j, L), c in f.to_dict().items():
                assert L == 0
                for s, (u, w) in enumerate(mons if v != 14 else [(0, 0)]):
                    if i + j + u + w > N - (h >= 11):
                        break
                    row = rows[i + u, j + w]
                    out = 11 * row + h if h < 11 else A + 4 * row + h - 11
                    m[out][14 * s + v if v != 14 else n - 1] = int(c)
    # Include the order-one terms in the derivatives of the unknowns.
    for s, (u, w) in enumerate(mons):
        for i in range(4):
            if u:
                m[A + 4 * rows[u - 1, w] + i][14 * s + i] += 6 * u
            if w:
                m[A + 4 * rows[u, w - 1] + i][14 * s + i + 4] += 6 * w
    mat = nmod_mat(m, p)
    r0 = mat.rank()
    r1 = nmod_mat([l[:-1] for l in m], p).rank()
    print((p, x, r, N), A + B, n, r0, r1, 'kernel', n - r0)
    assert r1 == n-1
    assert n-r0 == (1 if N == 6 else 0)


def joint(p, x, r):
    """Tangencies, coefficients of the x derivatives and common trace."""
    roots = [u for u in range(p) if (u**3-r**3) % p == 0]
    assert len(roots) == 3
    cols = []
    for a, rho in enumerate(roots):
        data = build(p, x, rho, 0)
        for i, row in enumerate(data[:-1]):
            vals = [int(v(0, 0, 0)) for v in row[:11]]
            v = vals[:9]+[int(i == j) for j in range(4)]
            cols.append([0]*(13*a)+v+[0]*(13*(2-a))+vals[9:])
    mat = nmod_mat(cols, p)
    assert mat.nrows() == 42 and mat.rank() == mat.ncols() == 41
    print("Joint system", p, roots, mat.rank())


if __name__ == '__main__':
    for j in (6, 7):
        jets(1009, 2, 3, j)
    jets(1013, 3, 7)
    joint(1009, 2, 3)
    joint(1021, 3, 7)
