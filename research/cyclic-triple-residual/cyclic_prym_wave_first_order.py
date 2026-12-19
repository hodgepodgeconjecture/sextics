"""First-order correction and nonzero logarithmic examples on the elliptic pairs.

Python 3.10 or later with python-flint 0.9. Prepared with OpenAI Codex
assistance. Each test is deterministic. See the note for the use of lifts.
"""

from cyclic_prym_wave_elliptic_pairs import (
    FIX,
    LARGE,
    SMALL,
    K,
    P,
    X,
    columns,
    disc,
    inv,
    right_matrix,
    shifted,
)
from flint import nmod_mat, nmod_poly


def motion(q, d, n, dq, hr, hl, dcoeffs, ref):
    """Choose logarithmic residues. Here X also serves as a formal s."""
    t = X
    mark = n - t * d
    coords = [i for i in range(P) if not mark(i)]
    assert len(coords) == 2

    def at(g, val):
        return nmod_poly([int(f(val)) for f in g], P)

    nsum = {}

    def add(j, i, value):
        nsum[j, i] = nsum.get((j, i), 0 * t) + int(value)

    for a in coords:
        Q = at(q, a)
        dd = d(a)
        dv = []
        for w, (dn, dd1) in enumerate(dcoeffs):
            tau = -(dn(a) - t(a) * dd1(a)) / mark.derivative()(a)
            dotq = at(dq[w], a) + at([v.derivative() for v in q], a) * tau
            dv.append((tau, dotq, dd1(a) + d.derivative()(a) * tau))
        x = X * dd**2

        def logstep(v, x=x, Q=Q, dd=dd):
            _, dotq, gd = v
            dx = 2 * X * dd * gd - dd**2 * dotq * inv(Q.derivative(), Q)
            val = (3 * inv(x + 1, Q) - 3 * x**2 * inv(x**3 + 1, Q)) * dx % Q
            mean = (val * Q.derivative() % Q)[2] / (3 * Q[3])
            return ((val - mean) * Q.derivative()) % Q

        b0, b1, b2 = map(logstep, dv)
        h = [-b2 * hl, b2, b1 + hl * b0]
        h = [v * pow(int(hr) * FIX[0][2], -1, P) for v in h]
        assert all(v.degree() <= 1 for v in h)
        value = sum(i * y for i, (_, y, _) in zip(h, dv))
        g = value * inv(Q.derivative(), Q) % Q
        D, rem = divmod(value + g.derivative() * Q - g * Q.derivative(), Q)
        assert rem == 0 and D.degree() <= 1
        numerator = [0 * t for _ in range(7)]

        def row(f, i):
            return nmod_poly([int(b[i]) for b in f], P)

        for i in range(7):
            prev = row(q, i)
            velocity = sum(
                j * (row(delta, i) + row([z.derivative() for z in q], i) * d0)
                for j, delta, (d0, _, _) in zip(h, dq, dv)
            )
            numerator[i] = D * prev - velocity - g.derivative() * prev + g * prev.derivative()
            assert numerator[i].degree() <= 4
        for j in range(5):
            v, rem = divmod(nmod_poly([int(y[j]) for y in numerator], P), t - int(a))
            assert rem == 0
            for i in range(6):
                add(j, i, v[i])
    answer = ref * right_matrix([nsum], LARGE, t)
    vec = [int(answer[i, 0]) for i in range(45, 55)]
    assert vec == [94, 88, 6, 67, 75, 80, 33, 37, 2, 39]
    print("Motion", vec)


def infinitesimal():
    """Compare the two constructions of the three Kodaira-Spencer matrices."""
    h, l, r, u, v = FIX[0]
    t = X
    n = -t * (l * l - u * u) - K * (r - v)
    d = K * (l - u + t * (r * r - v * v))
    a = 1 + t**6
    b = t**4 * h * d**2 + K * t**3 * n * d
    c = t * ((t * l * l + K * r) * d + K * n * (l + t * r * r)) * d**3
    o = d**6 + n**6
    q = a, b, c, o
    delta = disc(*q)
    assert delta.degree() == 24 and delta.gcd(delta.derivative() * o) == 1
    z = (9 * a * o - b * c) * inv(2 * (c * c - 3 * o * b), delta) % delta
    assert (a + b * z + c * z**2 + o * z**3) % delta == 0 and (
        b + 2 * c * z + 3 * o * z**2
    ) % delta == 0
    ft = sum(f.derivative() * z**i for i, f in enumerate(q)) % delta
    w = delta.derivative() * inv(ft**2 * (2 * c + 6 * o * z), delta) % delta

    def slope(i, j):
        return (K - 2 * j**6 * pow(i, -3, P)) % P, (K + 6 * j**5 * pow(i, -2, P)) % P

    hl, hr = slope(l, r)
    hu, hv = slope(u, v)
    dcoeffs = []

    def deriv(dh, dl, du):
        dr = (dh - hl * dl) * pow(hr, -1, P) % P
        dv = (dh - hu * du) * pow(hv, -1, P) % P
        dn = -2 * t * (l * dl - u * du) - K * (dr - dv)
        dd = K * (dl - du + 2 * t * (r * dr - v * dv))
        dcoeffs.append((dn, dd))
        db = t**4 * (dh * d**2 + h * 2 * dd * d) + K * t**3 * (dn * d + n * dd)
        dc = (
            t * ((t * l * l + K * r) * d + K * n * (l + t * r * r)) * 3 * dd * d**2
            + t
            * (
                (2 * l * dl * t + K * dr) * d
                + (t * l * l + K * r) * dd
                + K * dn * (l + t * r * r)
                + K * n * (dl + 2 * t * r * dr)
            )
            * d**3
        )
        do = 6 * (d**5 * dd + n**5 * dn)
        return (0 * t, db, dc, do)

    dq = [deriv(1, 0, 0), deriv(0, 1, 0), deriv(0, 0, 1)]
    values = [t**i * z**j % delta for j, i in SMALL]

    def pairing(g):
        m = w * sum(x * z**j for j, x in enumerate(g)) % delta
        return nmod_mat(
            [[int(((m * y * x) % delta)[23] / delta[24]) for x in values] for y in values], P
        )

    matrices = list(map(pairing, dq))
    base = matrices[2]
    assert [int(m.det()) for m in matrices] == [67, 8, 9]
    ma, mb = [base.inv() * m for m in matrices[:2]]
    comm = ma * mb - mb * ma
    assert int(comm.det()) == 31

    def coeffs(g):
        return {(j, i): t**0 * f[i] for j, f in enumerate(g) for i in range(7)}

    def block(g):
        return [shifted(coeffs(g), j, i) for j, i in SMALL]

    cols = list(columns(coeffs(q)))
    fixed = [cols[i][0] for i in list(range(39)) + list(range(49, 55))]
    basis = right_matrix(fixed + block(dq[2]), LARGE, t)
    ref = basis.inv()
    for g, m in zip(dq[:2], [ma, mb]):
        r = ref * right_matrix(block(g), LARGE, t)
        assert nmod_mat(r.tolist()[45:], P) == m
    motion(q, d, n, dq, hr, hl, dcoeffs, ref)
    print("Three determinants and commutator", *(m.det() for m in matrices), comm.det())


def split():
    p = 103
    k = 5 * pow(7, -1, p) % p
    t = nmod_poly([0, 1], p)
    roots = [i for i in range(p) if pow(i, 6, p) == 1]
    witnesses = [
        (1, 26, 2, 45),
        (46, 90, 1, 21),
        (47, 101, 1, 95),
        (56, 96, 1, 21),
        (57, 74, 1, 47),
        (102, 29, 1, 47),
    ]
    assert [i[0] for i in witnesses] == roots
    for lam, u, v, lead in witnesses:
        h = -k * lam % p
        assert h * (432 * h**3 + k**4) % p
        assert (v**6 + (k * (u + v) - h) * u * u) % p == 0
        assert u * v * (k * u * u + 6 * v**5) % p
        n = t * u * u + k * v
        d = -k * (u + t * v * v)
        a = 1 + t**6
        b = k * t**3 * (n - lam * t * d) * d
        o = n**6 + d**6
        delta = -4 * b**3 * o - 27 * a * a * o * o
        assert delta.degree() == 24 and delta.gcd(delta.derivative()) == 1 and n.gcd(d) == 1
        assert int(delta[24]) == lead
        for j in roots:
            f = n - j * t * d
            assert f.degree() == 2 and f.gcd(a * t * o * d * delta * f.derivative()) == 1
            assert (o - a * d**6) % f == 0
            assert (b - k * (j - lam) * t**4 * d**2) % f == 0
    print("Smooth tests", len(roots), "with", len(roots) ** 2, "quadratics")


if __name__ == "__main__":
    infinitesimal()
    split()
