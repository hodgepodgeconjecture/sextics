"""Five branches for successive elliptic motions on the fixed fourfold.

Python 3.10+ and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

p = 13
k = 5 * pow(7, -1, p) % p
base = (0, 1, 12, 0, 1)
seeds = [
    ((1, 0, 1, 0, 3), (6, 12, 8, 5)),
    ((1, 0, 1, 0, 9), (6, 9, 11, 11)),
    ((1, 0, 3, 0, 1), (6, 1, 8, 11)),
    ((0, 0, 1, 1, 3), (6, 4, 4, 6)),
    ((0, 0, 1, 12, 9), (6, 4, 4, 6)),
]
ctx = nmod_mpoly_ctx.get(("u", "v", "x", "y", "w", "Z"), p)
u, v, x, y, w, Z = ctx.gens()
F = (
    Z**2
    + sum(z**6 for z in (u, v, x, y, w))
    + k
    * (
        (u**3 + u * w * y + v * x * y) * Z
        + u**3 * v * x * y
        + u**2 * x * y * w**2
        + u * v * y**3 * w
    )
)


def branch(d, cubic):
    a, b, c, h = cubic
    delta = (
        b * b * c * c - 4 * b**3 * h - 4 * a * c**3 - 27 * a * a * h * h + 18 * a * b * c * h
    ) % p
    assert delta and a == 6 and d[1] == 0 and base[1] == 1
    assert F.derivative(5)(*base, a)
    coordinates = [nmod_poly([z, t], p) for z, t in zip(base, d)] + [nmod_poly(list(cubic), p)]

    def subst(f):
        out = nmod_poly([], p)
        for e, r in f.to_dict().items():
            row = nmod_poly([int(r)], p)
            for z, n in zip(coordinates, e):
                row *= z**n
            out += row
        return out

    assert not subst(F)
    coeffs = [subst(F.derivative(i)) for i in range(5)]
    s = nmod_poly([0, 1], p)
    coeffs += [s * g for g in coeffs]
    jac = nmod_mat([[int(g[j]) for g in coeffs] for j in range(7)], p)
    V, n = jac.nullspace()
    assert n == 3
    rows = [[base[i], *(int(V[i, j]) for j in range(3)), d[i]] for i in range(5)]
    T = nmod_mat(rows, p)
    assert T.det()
    covector = T.inv().tolist()[-1]
    return delta, list(map(int, covector))


def minors(values):
    return [
        int(
            nmod_mat(
                [[v[j] for j in (0, 2, 3, 4)] for i, v in enumerate(values) if i != m], p
            ).det()
        )
        for m in range(5)
    ]


def run():
    discs, e = zip(*(branch(d, z) for d, z in seeds))
    D = [d for d, z in seeds]
    print("Discriminants", *discs)
    print("Directions", *minors(D))
    print("Marks", *minors(e))
    assert discs == (9, 4, 4, 3, 3)
    assert minors(D) == [1, 2, 1, 1, 12]
    assert minors(e) == [12, 11, 12, 6, 7]
    # The direction on line five in the first four endpoint coordinates.
    assert all(
        (D[4][j] - sum(r * d[j] for r, d in zip((1, 11, 1, 12), D[:4]))) % p == 0
        for j in range(5)
    )
    print("Covectors", list(e))


if __name__ == "__main__":
    run()
