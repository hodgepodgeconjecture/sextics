"""Two derivative tests in cyclic-prym-wave-rational-traces.md.

Rational identities by SymPy and exact ranks over a prime field by python-flint.
Prepared with OpenAI Codex assistance.
"""

from functools import lru_cache
from itertools import product

import sympy as sp
from flint import nmod_mat, nmod_mpoly_ctx

PRIME = 1009
K = (5 * pow(7, -1, PRIME)) % PRIME
COORDS = nmod_mpoly_ctx.get(("U", "v", "y", "w"), PRIME, "deglex")
WEIGHTS = (1, 0, 0, 2)


def pair_identities():
    x, a, k, z, u, r = sp.symbols("x a k z u R")
    n = 1 + a * k**2
    d = z**2 - 4 * n
    ell = k * (x * u + 2 * a * k * (r + x * u))
    mid = u**6 + 1 + x**6 + k * (x * r**2 + u * r) + a * k**2 * (r + x * u) ** 2
    m = k * x + a * k**2 * (z**2 - 4) / d
    b = k + 2 * a * k**2 * (z**2 - 4 + 2 * k) * x / d
    c = k**2 * (1 + a * (z**2 - 4 + 4 * k)) * x**2 / d
    q = -z * r**3 + m * r**2 + b * u * r + u**6 + c * u**2 + 1 + x**6
    assert sp.cancel(q - (mid - z * r**3 + ell**2 / d)) == 0

    m, f, g = sp.symbols("m f g")
    q = -z * r**3 + m * r**2 + f * r + g
    h = sp.expand(q.diff(r) ** 2 - 3 * q * q.diff(r, 2) / 2)
    j = sp.expand(2 * q.diff(r) * h - 3 * q * h.diff(r))
    delta = sp.discriminant(q, r)
    assert sp.expand(j**2 - 4 * h**3 + 27 * delta * q**2) == 0
    assert sp.Poly(h, r).LC() == m**2 + 3 * z * f
    assert sp.Poly(j, r).LC() == -2 * m**3 - 9 * z * m * f - 27 * z**2 * g
    print("Pair equation and infinity maps checked")


@lru_cache(None)
def labels(degree, weight):
    return [
        e
        for e in product(range(degree + 1), repeat=4)
        if sum(e) == degree and (e[0] + 2 * e[3]) % 3 == weight
    ]


@lru_cache(None)
def monomials(degree, weight):
    return [COORDS.from_dict({e: 1}) for e in labels(degree, weight)]


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(i for i, v in enumerate(row) if v) for row in reduced.tolist()[:rank]]


def jacobian(f, degree):
    exponents = labels(degree, 0)

    def vec(g):
        terms = g.to_dict()
        assert set(terms).issubset(exponents)
        return [int(terms.get(e, 0)) for e in exponents]

    generators = [
        (i, h) for i, weight in enumerate(WEIGHTS) for h in monomials(degree - 5, weight)
    ]
    rows = [vec(f.derivative(i) * h) for i, h in generators]
    basis = pivots(nmod_mat(rows, PRIME).transpose())
    grad = nmod_mat([rows[i] for i in basis], PRIME)
    kernel, dim = grad.nullspace()
    assert dim == sum(max(e) <= 4 for e in exponents) == {6: 24, 12: 13}[degree]
    dual = nmod_mat([row[:dim] for row in kernel.tolist()], PRIME)

    def quotient(forms):
        return nmod_mat([vec(g) for g in forms], PRIME) * dual

    if degree == 6:
        mons = monomials(6, 0)
        return [mons[i] for i in pivots(quotient(mons).transpose())]

    selected = [generators[i] for i in basis]
    columns = pivots(grad)
    inverse = nmod_mat([[row[j] for j in columns] for row in grad.tolist()], PRIME).inv()

    def lift(g):
        coeff = vec(g)
        v = nmod_mat([[coeff[j] for j in columns]], PRIME) * inverse
        # All calls here are on products satisfying the first equations.
        assert (v * grad).tolist()[0] == coeff
        return [(i, int(t) * h) for t, (i, h) in zip(v.tolist()[0], selected) if t]

    return quotient, lift


def threefold(x, a):
    U, v, y, w = COORDS.gens()
    k = K
    q = U**3 + U * y * w + x * v * y**2
    r = x * U**3 * v * y**2 + x * U**2 * w**2 * y**2 + U * v * y**3 * w
    f = U**6 + v**6 + (1 + x**6) * y**6 + w**6 + k * r + a * k * k * q**2
    fa = k * k * q**2
    fx = (
        6 * x**5 * y**6
        + k * (U**3 * v * y**2 + U**2 * w**2 * y**2)
        + 2 * a * k * k * q * v * y**2
    )
    fax = 2 * k * k * q * v * y**2
    fxx = 30 * x**4 * y**6 + 2 * a * k * k * v**2 * y**4
    velocities = [fa, fx]
    second = [[0, fax], [fax, fxx]]
    basis = jacobian(f, 6)
    project, lift = jacobian(f, 12)
    assert len(basis) == 24
    blocks = [project([g * t for g in basis]).tolist() for t in velocities]
    first = nmod_mat([left + right for left, right in zip(*blocks)], PRIME)
    kernel, count = first.transpose().nullspace()
    assert first.rank() == 20 and count == 4
    remaining = [sum(int(kernel[i, j]) * g for i, g in enumerate(basis)) for j in range(count)]

    def conditions(g, h):
        lifts = [lift(g * t) for t in velocities]
        terms = []
        for c, t in enumerate(velocities):
            dg = sum(z.derivative(i) for i, z in lifts[c]) + h * t
            for b, s in enumerate(velocities):
                terms.append(
                    dg * s + g * second[c][b] - sum(z * t.derivative(i) for i, z in lifts[b])
                )
        return sum(project(terms).tolist(), [])

    rows = [conditions(g, 0) for g in remaining] + [conditions(COORDS.constant(0), 1)]
    assert nmod_mat(rows, PRIME).rank() == 5
    print("Threefold at", (x, a), "first rank 20, remaining rank 5")


def curve():
    ctx = nmod_mpoly_ctx.get(("z", "u"), PRIME, "deglex")
    z, u = ctx.gens()
    k = K
    a, x = 1, 2
    w = z * z - 4
    d = w - 4 * a * k * k
    A = -z * d
    B = k * x * d + a * k * k * w
    C = (k * d + 2 * a * k * k * x * (w + 2 * k)) * u
    E = (1 + x**6 + u**6) * d + k * k * (1 + a * (w + 4 * k)) * x * x * u * u
    delta = B**2 * C**2 - 4 * A * C**3 - 4 * B**3 * E - 27 * A**2 * E**2 + 18 * A * B * C * E
    p = delta // d
    assert d * p == delta
    f = p.subs({"z": 3})
    df = f.derivative(1)
    assert f.gcd(df) == 1 and f.degrees() == (0, 12)
    jets = [ctx.constant(1)]
    for i in range(8):
        t = jets[-1]
        jets.append(6 * p * t.derivative(0) - (6 * i + 1) * t * p.derivative(0))

    columns = [6 * (u**i).derivative(1) * f - 43 * u**i * df for i in range(87)]
    columns += [g.subs({"z": 3}) * f ** (8 - i) for i, g in enumerate(jets)]

    def vec(g):
        coeff = g.to_dict()
        assert all(i == 0 and 0 <= j <= 96 for i, j in coeff)
        return [int(coeff.get((0, i), 0)) for i in range(97)]

    assert nmod_mat(list(map(vec, columns)), PRIME).rank() == 96
    print("Curve at (2, 1, 3) rank 96 including 87 exact columns")


if __name__ == "__main__":
    pair_identities()
    threefold(2, 1)
    threefold(4, 3)
    curve()
