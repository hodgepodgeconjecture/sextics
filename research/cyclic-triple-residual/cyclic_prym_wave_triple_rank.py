"""Reproduce the rank and the missing direction for collinear triples.

Python 3.10+, python-flint 0.9 and SymPy.
Prepared with OpenAI Codex assistance.
"""

from cyclic_prym_wave_triples import (
    add,
    elimination,
    equations,
    g,
    initialize,
    jac,
    lin,
    p,
    poly,
    wedge,
)
from flint import nmod, nmod_mat, nmod_poly

# Coefficients in the degree-43 algebra. The symbol g is also used
# to store polynomials in the independent fiber coordinate.
x, z, a = (nmod(t, p) for t in (2, 3, 1))
R, b, d, _ = elimination(x, z, a)


def aspoly(v):
    return v if isinstance(v, nmod_poly) else poly([int(v)])


def inv(v):
    e, c, _ = v.xgcd(R)
    assert e == 1
    return c


def convert(x):
    return x if isinstance(x, Jet) else Jet(x)


class Jet:
    """A value in the finite algebra and one total derivative."""

    def __init__(self, a, b=0):
        self.v = aspoly(a) % R
        self.d = aspoly(b) % R

    def __add__(self, o):
        o = convert(o)
        return Jet(self.v + o.v, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return o + (-self)

    def __mul__(self, o):
        o = convert(o)
        return Jet(self.v * o.v, self.d * o.v + self.v * o.d)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = convert(o)
        v = inv(o.v)
        return Jet(self.v * v, (self.d - self.v * v * o.d) * v)

    def __rtruediv__(self, o):
        return convert(o) / self

    def __pow__(self, n):
        assert n > 0
        v = self.v.pow_mod(n - 1, R)
        return Jet(self.v * v, n * self.d * v)


def det(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return (a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)) % R


def tangents(point):
    def eq(v):
        return [r.d for r in equations(*[Jet(y, h) for y, h in zip(point, v)])[:3]]

    C = [eq([int(i == j) for i in range(6)]) for j in range(6)]
    invdet = inv(det(C[3:]))
    for i in range(3):
        q = [int(i == j) for j in range(3)]
        for j in range(3):
            A = C[3:].copy()
            A[j] = C[i]
            q.append(-det(A) * invdet % R)
        assert not any(eq(q))
        yield [Jet(y, h) for y, h in zip(point, q)]


def basepoly(x, z, a):
    m, L, c, G, n, _ = initialize(x, z, a)
    I = m * m + L * g
    J = 2 * m**3 + 3 * m * L * g + G * (g**6 + c * g * g + n)
    v = (4 * I**3 - J * J) / G
    w = I * (2 * I * J.derivative() - 3 * I.derivative() * J)
    return v, w, I, J


def wavedirection(point, v):
    x, z, a, _, _, d = point
    _, _, _, A, B, H, _ = equations(*point)
    m, L, c, G, n, _ = initialize(x, z, a)
    I = [m * m, L]
    J = [2 * m**3 + G * n, 3 * m * L, G * c, Jet(0), Jet(0), Jet(0), G]
    D = [
        (
            4
            * sum(
                r * s * t
                for i, r in enumerate(I)
                for j, s in enumerate(I)
                for h, t in enumerate(I)
                if i + j + h == k0
            )
            - sum(r * s for i, r in enumerate(J) for j, s in enumerate(J) if i + j == k0)
        )
        / G
        for k0 in range(13)
    ]
    assert all(r.v == v[i] for i, r in enumerate(D))
    # s_i=sum t^i for three roots
    s = [Jet(3), -A, A * A - 2 * B]
    for j in range(3, 13):
        s.append(-A * s[-1] - B * s[-2] - d * s[-3])
    F = H / (z * z)
    ds = F.d * inv(F.v) % R
    dv = poly([r.d[0] for r in D])
    V = []
    for j in range(13):
        u = poly([])
        for i in range(j + 1, 13):
            u += s[i - j - 1].v * (ds * v[i] - dv[i]) - s[i - j].d * v[i + 1] * (i + 1) / (i - j)
        V.append(u % R)
    return V, dv, poly([t.d[0] for t in I]), poly([t.d[0] for t in J])


def ranktest():
    pt = [x, z, a, g, b, d]
    Delta, w, I, J = basepoly(x, z, a)
    assert Delta.gcd(Delta.derivative()) == 1

    def row(f):
        return [int(f[i]) for i in range(13)]

    e = [row(6 * (g**i).derivative() * Delta - g**i * Delta.derivative()) for i in range(3)] + [
        row(w)
    ]
    e, rank = nmod_mat(e, p).rref()
    assert rank == 4
    E = e.tolist()
    piv = [next(i for i, x in enumerate(r) if x) for r in E]

    def reduce(V):
        for j, r in zip(piv, E):
            V = [(u - c * V[j]) % R for u, c in zip(V, r)]
        return [u for j, u in enumerate(V) if j not in piv]

    jets = list(tangents(pt))
    data = [wavedirection(y, Delta) for y in jets]
    A = [reduce(V) for V, _, _, _ in data]
    O = [poly([])] * 9

    def neg(A):
        return [-u for u in A]

    def coeff(a):
        return [[int(u[j]) for u in a] for j in range(43)]

    T = nmod_mat(coeff(A[0] + A[1] + A[2]), p)
    V = nmod_mat(
        coeff(O + A[2] + neg(A[1])) + coeff(neg(A[2]) + O + A[0]) + coeff(A[1] + neg(A[0]) + O),
        p,
    )
    assert (T.rank(), V.rank()) == (24, 26)
    print("Tensor rank 24, wedge rank 26")

    # Compute the annihilator directly by interpolation at the branch points.
    invd = Delta.derivative().xgcd(Delta)[1]

    def respoly(f):
        return int((f * invd % Delta)[11] / Delta[12])

    def bil(f):
        return nmod_mat([[respoly(f * g**i) for i in range(13)]], p)

    W = 2 * I * J.derivative() - 3 * I.derivative() * J
    WV = nmod_mat([row(w)], p).transpose()

    def trunc(A):
        B = A - (A * WV)[0, 0] / (bil(W) * WV)[0, 0] * bil(W)
        assert (B * nmod_mat(E, p).transpose()).rank() == 0
        return [B[0, i] for i in range(13) if i not in piv]

    L0 = nmod_mat(
        [trunc(bil(I.derivative() * j - i * J.derivative())) for _, _, i, j in data], p
    )
    U = nmod_mat([[v for q in L0.tolist() for v in q]], p).transpose()
    assert (V * U).rank() == 0 and L0.rank() == 3

    # The functional on the symbol. Temporarily omit -1/6 and the
    # common factors from the chart volume and normalized generator.
    def raw(f):
        return [int(r[0]) for r in reduce([aspoly(f[i]) for i in range(13)])]

    assert (L0 * nmod_mat([raw(Delta)], p).transpose()).rank() == 0
    P = L0 * nmod_mat([raw(f) for _, f, _, _ in data], p).transpose()
    assert P == P.transpose()

    def shape(pt):
        m, L, c, _, n, _ = initialize(*pt[:3])
        z = pt[1]
        h = L / (3 * z)
        Z = z.d[0] / z.v[0]
        N = n.d[0] / n.v[0]
        return [
            m.d[0] - m.v[0] * (N + 2 * Z) / 3,
            h.d[0] - h.v[0] * (N / 2 + Z / 3),
            c.d[0] - c.v[0] * (2 * N / 3),
        ]

    B = nmod_mat([shape(y) for y in jets], p).inv()
    G = B * P * B.transpose()
    assert G[0, 2] - G[1, 1] == 364
    print("Annihilator rank 3, scaled wave pairing 364")


def perturb():
    x, z, a = (nmod(t, p) for t in (35, 3, 1))
    R, b, d, _ = elimination(x, z, a)
    rows = []
    for r, _ in R.roots():
        m, L, _, _, _, th = initialize(x, z, a)
        _, _, _, _, _, T, _ = equations(x, z, a, r, b(r), d(r))
        dg, db, _, dm, dL, dH, dth = jac((x, z, a, r, b(r), d(r)))
        dz = [0, 1, 0]
        q = lin((1 / (6 * T), dH))
        l = lin((-1 / (6 * th), dth), (1 / (3 * z), dz))
        S = lin((1, dg), (-r, q))
        B = lin((1, db), (-m * m, dg), (-2 * r * m, dm), (-3 * (b(r) - r * m * m), q))
        A = lin((1 / (2 * L), S))
        C = lin((1 / (2 * L * L), B), ((r * r / 4 - 2 * m * m) / L, A))
        rows.append(
            add(
                wedge(lin((3, q), (-2 / L, dL), (1, l)), C),
                wedge(lin((-4 * m / L, dm), (4 * m * m / L, q)), A),
            )
        )
    assert nmod_mat(rows, p).rank() == 3
    print("Three missing tensor directions recovered by the first derivative")


if __name__ == "__main__":
    ranktest()
    perturb()
