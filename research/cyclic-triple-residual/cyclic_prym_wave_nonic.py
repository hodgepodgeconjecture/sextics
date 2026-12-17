"""Exact checks for the nonic projection. Prepared with OpenAI Codex assistance."""

from flint import nmod_mat, nmod_poly
from sympy import QQ, cancel, symbols
from sympy.polys.rings import ring

PRIME = 1009
POINT = (2, 4, 3)
v = nmod_poly([0, 1], PRIME)


def coordinates():
    x, a, t, k, w, r, n = symbols("x a t k w r n")
    d = w + a
    f = 1 - a * d / w
    chi = f - (4 / k**2 + 1 / d) * (f - 1)
    mu = 4 / k**2 - 1
    assert cancel(chi - d * (1 + mu * a) / w) == 0
    jac = d.diff(w) * f.diff(a) - d.diff(a) * f.diff(w)
    assert cancel(jac + d**2 / w**2) == 0
    u = 1 + (k * x + d) * r
    g = (k - 2) * x - k / d
    h = k * x + (f - 1) * g
    j = k**2 * (x**2 - 1 / d) + (f - 1) * g**2
    q = f * u**2 + 2 * h * t * r * u + j * (t * r)**2 - 4 * (n * r**3 + t**6)
    W = u + (k - 2) * x * t * r
    V = t * r
    F = w * ((W + 2 * x * V)**2 - 4 * (t**6 + n * r**3) - a * W**2) - (k * V - a * W)**2
    assert cancel(F - w * q) == 0
    # disc Q_0 = D / w^3
    ratio = d**3 * (f - 1)**4 * (d * (1 + mu * a) / w)**5 / w**3
    assert cancel(ratio - (d / w)**12 * a**4 * (1 + mu * a)**5) == 0


def discriminant():
    ring_q, x, a, t, w, r, n, k = ring("x a t w r n k", QQ)
    W = 1 + (k * x + w + a + (k - 2) * x * t) * r
    V = t * r
    F = w * ((W + 2 * x * V)**2 - 4 * (t**6 + n * r**3) - a * W**2) - (k * V - a * W)**2
    l, m, d, o = (F.coeff_wrt(r, i) for i in (3, 2, 1, 0))
    delta = m**2 * d**2 - 4 * l * d**3 - 4 * m**3 * o + 18 * l * m * d * o - 27 * l**2 * o**2
    D = delta.exquo(w)
    assert D.degree(w) == 9 and D.coeff_wrt(w, 9) == 16 * (1 - a)**3 * t**6
    Dn = D.diff(n)
    assert Dn.degree(w) == 6
    # Specialize k and n after the independent n derivative.
    def protected(poly):
        return poly.subs(k, QQ(5, 7)).compose(n, 1 + x**6)

    D = protected(D)
    return D, protected(Dn), (x, a, t), w


def reduce_mod(value):
    return int(value.numerator) * pow(int(value.denominator), -1, PRIME) % PRIME


def at(poly):
    for index, value in ((6, 0), (5, 0), (4, 0), *reversed(list(enumerate(POINT)))):
        poly = poly.evaluate(index, value)
    return nmod_poly([reduce_mod(poly.get((i,), QQ.zero)) for i in range(poly.degree() + 1)], PRIME)


def matrices(p, jets):
    marks, cols = [], [[], [], []]
    for i in range(8):
        vel = 1, i + 1, (i + 1)**2
        s = (i + sum(j * z for j, z in zip(vel, POINT))) % PRIME
        assert p(s) and all(s != u for u, _ in marks)
        marks.append((s, vel))
        for group, dp, ds in zip(cols, jets, vel):
            h = dp + p.derivative() * ds
            lam = h(s) / p(s)
            col, rem = divmod(h - p * lam, v - s)
            assert not rem
            col += p.derivative() * lam / 9
            assert col.degree() <= 7
            group.append([int(col[j]) for j in range(8)])
    A, B, C = (nmod_mat(group, PRIME).transpose() for group in cols)
    zero = A - A
    blocks = [[zero, -C, B], [C, zero, -A], [-B, A, zero]]
    wedge = nmod_mat([sum(rows, []) for block in blocks
                      for rows in zip(*(m.tolist() for m in block))], PRIME)
    dets = [int(m.det()) for m in (A, B, C, wedge)]
    assert dets == [331, 518, 470, 557]
    return marks, dets


def interpolation(p, px, target, marks):
    # Directly solve both algebraic congruences, without the moving matrices.
    H, Hx = v**0, v * 0
    for s, vel in marks:
        H, Hx = H * (v - s), Hx * (v - s) - H * vel[0]
    assert H.gcd(p).degree() == H.gcd(H.derivative()).degree() == 0
    # Only L_x and C are used, with degrees < 8 and <= 8 respectively.
    def column(L, C):
        tangent = (L * Hx + C * H.derivative()) % H
        branch = (L * px + C * p.derivative()) % p
        return [int(tangent[i]) for i in range(8)] + [int(branch[i]) for i in range(9)]

    cols = [column(v**i, 0) for i in range(8)] + [column(0, v**i) for i in range(9)]
    mat = nmod_mat(cols, PRIME).transpose()
    assert mat.rank() == 17
    rhs = nmod_mat([[0]] * 8 + [[int(((H * target) % p)[i])] for i in range(9)], PRIME)
    sol = mat.solve(rhs)
    assert mat * sol == rhs
    L, C = (nmod_poly([int(sol[j, 0]) for j in indices], PRIME)
            for indices in (range(8), range(8, 17)))
    wanted = v * 0
    for s, vel in marks:
        h = L(s) / H.derivative()(s)
        assert C(s) == h * vel[0] * H.derivative()(s)
        numerator = px + p.derivative() * vel[0]
        scaled = numerator - p * (numerator(s) / p(s))
        term, rem = divmod(scaled, v - s)
        assert not rem
        wanted += term * h
    assert wanted + p.derivative() * C[8] == target
    return int(mat.det())


def main():
    coordinates()
    D, Dn, base, w = discriminant()
    q = at(D)
    assert q.degree() == 9 and q.gcd(q.derivative()).degree() == 0
    p = q / q[9]
    jets = []
    for z in base:
        dq = at(D.diff(z))
        jets.append((dq - p * dq[9]) / q[9])
    marks, dets = matrices(p, jets)
    target = at(Dn) * POINT[0] / q[9]
    assert target.degree() == 6
    det = interpolation(p, jets[0], target, marks)
    print("Degrees 9 and 6, squarefree, moving determinants", dets)
    print("Tangency and branch interpolation determinant", det)


if __name__ == "__main__":
    main()
