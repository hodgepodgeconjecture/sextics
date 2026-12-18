"""Reconstruct level weights over a differential field. Prepared with OpenAI Codex assistance."""

from cyclic_prym_wave_targets import jet, labels
from flint import nmod_mat, nmod_mpoly_ctx

P = 1009
K = nmod_mpoly_ctx.get(("s", "t", "u", "x"), P)
s, t, u, x = K.gens()
one = K.constant(1)
zero = K.constant(0)
z, a = s + 8, t + 1


def inv(k):
    return pow(int(k), -1, P)


def indices(n):
    return [(i, h - i) for h in range(n + 1) for i in range(h + 1)]


def at(f, n):
    return K.from_dict({v: int(h) for v, h in f.terms() if sum(v[:2]) <= n})


def reciprocal(f, n):
    c = inv(f[0, 0, 0, 0])
    m = f * c - 1
    g = one
    for _ in range(n):
        g = 1 - at(m * g, n)
    assert at(f * g * c, n) == 1
    return g * c


def data(n):
    n += 1
    k = 5 * inv(7) % P
    w = z * z - 4
    d = reciprocal(w - 4 * a * k * k, n)
    m = k * x + at(a * k * k * w * d, n)
    b = k + at(2 * a * k * k * (w + 2 * k) * d, n) * x
    c = at(k * k * (1 + a * (w + 4 * k)) * d, n) * x**2
    I = at(m * m + 3 * z * b * u, n)
    J = at(2 * m**3 + 9 * z * m * b * u + 27 * z * z * (u**6 + x**6 + 1 + c * u**2), n)
    Qz = 6 * z * d - 2 * reciprocal(z, n)
    Qa = 4 * reciprocal(a, n) + 20 * reciprocal(1 + 4 * a, n) - 12 * k * k * d

    def target(e):
        h = [zero, zero, zero]
        for (i, iz, ia, l, j, last), f in jet(e).items():
            value = (int(f.numerator) * inv(f.denominator)) % P
            h[l] += value * x**i * u**j * z**iz * a**ia
        C, B, A = [at(f * d, n) for f in h]
        return (
            at(2 * m * A + 3 * z * B, n),
            at((6 * m * m + 9 * z * b * u) * A + 9 * z * m * B + 27 * z * z * C, n),
        )

    directions = [target(e) for e in labels]
    assert len(directions) == 26
    gradients = [tuple(f.derivative(i) for f in (I, J)) for i in (2, 3)]
    gradients.append(
        tuple(r * f - u * f.derivative(2) - x * f.derivative(3) for r, f in ((4, I), (6, J)))
    )
    return I, J, Qz, Qa, directions, gradients


def block(n, degs, cols):
    slots = {
        (i, j, k): r
        for r, (i, j, k) in enumerate(
            ((i, j, k) for i, d in enumerate(degs) for j, k in indices(d))
        )
    }
    nc = len(cols)
    mats = {v: nmod_mat(len(slots), nc, P) for v in indices(n)}
    for l, col in enumerate(cols):
        for i, poly in enumerate(col):
            for (a, b, j, k), c in poly.terms():
                if a + b <= n:
                    mats[a, b][slots[i, j, k], l] = c
    return mats


def subtract(i, j):
    return i[0] - j[0], i[1] - j[1]


def split(M, i, j):
    return nmod_mat([[M[r, k] for k in range(i, j)] for r in range(M.nrows())], P)


def op(n, facts, L):
    I, J, Qz, Qa, _, _ = facts
    dI, dJ = [[f.derivative(i) for i in (2, 3, 0, 1)] for f in (I, J)]
    Z = zero
    sets = [indices(h) for h in (6, 6, 4, 4, 5, 5, 3, 3, 5, 1, 5, 4, 3, 5)]
    for k in (0, 1, 5):
        sets[k].pop()
    free = (2, 6)
    variables = [(i, u**j * x**k) for i, H in enumerate(sets) if i not in free for j, k in H] + [
        (i, u**j * x**k) for i in free for j, k in sets[i]
    ]
    assert len(variables) == 236
    proj = {i: [k for k, (j, h) in enumerate(variables) if i == j] for i in range(len(sets))}
    # The level-independent lift and both tangencies.
    dL = [L.derivative(i) for i in (0, 1)]
    B = [(v, w, Z) for v, w in zip(dI, dJ)]
    B += [(Z, -3 * inv(2) * I * v, w) for v, w in zip(dI, dJ)]
    B += [
        (-2 * I, -3 * J, Z),
        (J, 6 * I**2, Z),
        (Z, -J, 4 * I),
        (Z, I**2, -J),
        (Z, 3 * inv(2) * I**2, Z),
        (Z, Z, -I),
    ]
    T = [Z, Z] + dL + 6 * [Z] + [-2 * L, Z, Z, 2 * one]
    U = 6 * [Z] + dL + [Z, -3 * (4 - L) * L, Z, Z, -3 * (4 - L), Z]
    A = block(
        n, (7, 11, 10, 5, 3), [tuple(g * h for g in B[i] + (T[i], U[i])) for i, h in variables]
    )
    assert A[0, 0].nrows() == 211
    B0 = split(A[0, 0], 0, 211)
    inv0 = B0.inv()
    R = {}
    identity = nmod_mat([[int(i == j) for j in range(25)] for i in range(25)], P)
    for ix in indices(n):
        r = split(A[ix], 211, 236)
        for h, entry in R.items():
            b = subtract(ix, h)
            if min(b) >= 0:
                r += split(A[b], 0, 211) * entry
        R[ix] = -inv0 * r
    for ix, entry in list(R.items()):
        R[ix] = nmod_mat(
            entry.tolist() + (identity if ix == (0, 0) else nmod_mat(25, 25, P)).tolist(), P
        )

    def rows(slots):
        L = [j for i in slots for j in proj[i]]
        H = {}
        for ix, r in R.items():
            l = r.tolist()
            H[ix] = nmod_mat([l[j] for j in L], P)
        return H

    # Zero-order terms of the divergence. The two base derivatives are separate.
    lam_inv = reciprocal(L, n)
    co = [Z, Z, -inv(6) * Qz, -inv(6) * Qa]
    cp = co + 4 * [Z] + [-4 * one, Z, 2 * inv(3) * one, Z, Z, -5 * inv(3) * lam_inv]
    cq = 4 * [Z] + co + [Z, 6 * one, Z, -one, 10 * lam_inv - 1, Z]
    C = block(
        n - 1,
        (5, 4),
        [
            (
                cp[i] * h + (h.derivative(i + 2) if i < 2 else 0),
                cq[i] * h + (h.derivative(i - 2) if i in (4, 5) else 0),
            )
            for i, h in variables
        ],
    )
    D = {}
    for ix in indices(n - 1):
        d = nmod_mat(36, 25, P)
        for h in C:
            b = subtract(ix, h)
            if min(b) >= 0:
                d += C[h] * R[b]
        v = d.tolist()
        assert all(not any(row) for row in v[15:21] + v[31:])
        D[ix] = nmod_mat(v[:15] + v[21:31], P)
    return rows((12, 13)), rows((3, 7)), D, R, variables


def system(n, levels):
    data0 = data(n)
    results = [op(n, data0, L) for L in levels]
    targets = block(n, (3, 5), data0[4])
    grad = block(n, (3, 5), data0[5])
    ng = len(levels)
    j = indices(n)
    jm = indices(n - 1)
    rows = 31 * len(j) + 25 * ng * len(jm)
    cols = (25 * ng + 3) * len(j)
    M = nmod_mat(rows, cols + 26, P)

    def add(a, b, U, c=1):
        for i, r in enumerate(U.tolist()):
            for l, q in enumerate(r):
                if q:
                    M[a + i, b + l] = (int(M[a + i, b + l]) + int(q) * c) % P

    for k, ix in enumerate(j):
        add(31 * k, cols, targets[ix], -1)
        for i, q in enumerate(j):
            b = subtract(ix, q)
            if min(b) >= 0:
                add(31 * k, 25 * ng * len(j) + 3 * i, grad[b])
                for l, (R, T, D, _, _) in enumerate(results):
                    add(31 * k, 25 * (l + ng * i), R[b])
    for k, ix in enumerate(jm):
        for l, (R, T, D, _, _) in enumerate(results):
            h = 31 * len(j) + 25 * (ng * k + l)
            for i, q in enumerate(j):
                col = 25 * (ng * i + l)
                b = subtract(ix, q)
                if min(b) >= 0:
                    add(h, col, D[b])
                if b == (-1, 0):
                    for q0 in range(25):
                        M[h + q0, col + q0] = ix[0] + 1
                if min(b[0], b[1] + 1) >= 0:
                    add(h, col, T[b[0], b[1] + 1], ix[1] + 1)
    r = split(M, 0, cols).rank()
    size = (rows, cols, r, M.rank())
    print("Order", n, "rows, columns, ranks", size, flush=True)
    return M, results, data0, size


def candidate(n):
    root = one
    for _ in range(n + 2):
        root = 1 + at((t - (root - 1) ** 2) * inv(2), n + 1)
    assert at(root**2 - a, n + 1) == 0
    g = inv(2) * 7 * one + (z * z - 64) * inv(16)
    return [at(4 - (g + h * root * inv(2)) ** 2, n + 1) for h in (-1, 1)]


def check_curves():
    # Only the center is needed here, in the original two-variable representation.
    from cyclic_prym_wave_transport import I, J, Level, common
    from cyclic_prym_wave_transport import P as discr

    assert common.gcd(common.derivative(2)) == 1 and common.degrees()[2] == 12
    assert common.gcd(I.resultant(J.derivative(1), 1)) == 1
    for d in (3, 4):
        # Level also checks separability at x=0.
        surface = Level(d)
        F = surface.F
        assert F.gcd(discr) == 1 and F.gcd(F.derivative(1)) == 1
        assert F.gcd(F.derivative(2)) == 1
        g, r = divmod(F.resultant(F.derivative(1), 1), common**3)
        assert not r and g.degrees()[2] == 60
        assert g.gcd(common) == 1 and g.gcd(g.derivative(2)) == 1
        # On x=1 at infinity the quadratic misses u^6=-1.
        from cyclic_prym_wave_transport import u as U
        from cyclic_prym_wave_transport import x as X

        q = sum((int(I[0, i, 2 - i]) * U**i for i in range(3)), 0 * X)
        assert q.gcd(U**6 + 1) == 1


def unpack(solution, level, info):
    R, variables = info[3:]
    h = [zero] * 14
    for j, ix in enumerate(indices(2)):
        b = 25 * (2 * j + level)
        f = nmod_mat([[int(c)] for c in solution[b : b + 25]], P)
        for k, r in R.items():
            i = ix[0] + k[0]
            j1 = ix[1] + k[1]
            if i + j1 <= 2:
                powers = s**i * t**j1
                for (index, m), c in zip(variables, (r * f).entries()):
                    h[index] += int(c) * m * powers
    return h


def direct_solution(M, results, facts, levels):
    ker, h = M.nullspace()
    assert h == 8
    T = split(ker, 0, h)
    n = M.ncols()
    W = nmod_mat(T.tolist()[-26:], P)
    I, J, Qz, Qa, directions, _ = facts
    I, J = at(I, 2), at(J, 2)
    A = nmod_mat([[int(f[0, 0, i, 3 - i]) for f, g in directions] for i in (1, 3)], P)
    leading = A * W
    assert leading.rank() == 2
    j = next(i for i in range(h) if leading[1, i])
    vec = [int(T[i, j]) for i in range(n)]
    target = sum(
        (c * (12 * I**2 * f - 2 * J * g) for c, (f, g) in zip(vec[-26:], directions)), zero
    )
    G = at(4 * I**3 - J**2, 2)
    deriv = (2, 3, 0, 1)

    def cleared(Y, H):
        # H^2 times the literal operator on Y/H.
        ans = zero
        for i, v in zip(deriv, Y):
            ans += at(
                H * v * G.derivative(i) - 6 * G * (H * v.derivative(i) - v * H.derivative(i)), 1
            )
        return ans + at(H * G * (Y[2] * Qz + Y[3] * Qa), 1)

    # Independent check of the gradient compensator.
    coeff = [
        sum((vec[300 + 3 * k + i] * s**a0 * t**b0 for k, (a0, b0) in enumerate(indices(2))), zero)
        for i in range(3)
    ]
    total = cleared([coeff[0] - u * coeff[2], coeff[1] - x * coeff[2], zero, zero], one)
    moment = zero
    for level, L in enumerate(levels):
        y = unpack(vec, level, results[level])
        H = at(L * I**3 - G, 2)
        num = [at(L * (J * y[i] + I**2 * y[4 + i]), 2) for i in range(4)]
        A0, B0 = y[12:]
        source = at(12 * I**2 * A0 - 2 * J * B0, 2)
        assert at(cleared(num, H) - source * H**2, 1) == 0
        total += source

        # Check the entire moving moment by reducing the numerator under H_u.
        def vel(i, y=y, L=L):
            return y[i] * L.derivative(0) + y[i + 1] * L.derivative(1)

        U = at(I * vel(2) + J * vel(6) * reciprocal(4 - L, 2), 2)
        assert U.degrees()[2] <= 9
        moment += K.from_dict(
            {k[:2] + (0, 0): int(c) for k, c in U.terms() if k[2] == 9 and k[3] == 0}
        )
        assert not any(k[2] == 9 and k[3] for k, c in U.terms())
    assert at(total - target, 1) == 0
    assert at(moment - 3 * (27 * z * z) * 3 * z * int(leading[1, j]) * inv(24), 2) == 0
    print("Eight compatible targets, two independent slope coefficients")


def main():
    check_curves()
    for n, expected in enumerate(
        ((31, 53, 31, 31), (143, 159, 143, 143), (336, 318, 318, 336), (610, 530, 530, 556))
    ):
        L = candidate(n)
        M, results, facts, size = system(n, L)
        assert size == expected
        if n == 2:
            direct_solution(M, results, facts, L)


if __name__ == "__main__":
    main()
