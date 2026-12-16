"""Geometric integrality tests for the 16 small toric projections.

Run from the repository root. Uses the fixed coefficients and record check
of cyclic_prym_middle. Prepared with OpenAI Codex assistance.
"""
from itertools import product
from math import prod

from flint import fmpz_mpoly_ctx, fmpz_mat

from cyclic_prym_middle import TERMS, record
from cyclic_toric_curves import classify, deck, det, hull, sub

Z = fmpz_mpoly_ctx.get(list("uvTxyw"))

# Two minors per polygon. Low bit first in lexicographic lattice order.
# Columns come in pairs at each lattice point. No minor selection at runtime.
MASKS = {
    0: ((0x3f8324de, 0x1ffff), (0x3a2b24fe, 0xfa7ff)),
    1: ((0x3fb6007e, 0x37fff), (0x1e36a53e, 0xfbff3)),
    2: ((0x37b660d6, 0x3f7ff), (0x1b27e59c, 0xff7f3)),
    3: ((0x37403d7e, 0x1ffff), (0x1b63bd1c, 0xfb7fb)),
    4: ((0x1e3fbee0c726, 0xfdfffff), (0x16bfba61d72c, 0x2ffcffff)),
    5: ((0x3ff374183b96, 0xf7fffff), (0x3ed35439f716, 0x2f7effff)),
    6: ((0x46ef4dfdc0f6, 0x3ff7ffff), (0x1f875ae3e5fc, 0x7ffbfffd)),
    7: ((0x46ef7d1f0e7c, 0x3ff7ffff), (0xb52aff560fe6, 0xfffbbffd)),
    8: ((0x46ee4dff8af4, 0x3ff7ffff), (0x1f87dc2fa7dc, 0x7ffbfffd)),
    9: ((0x46ef7d1f0e7c, 0x3ff7ffff), (0xb52aff560fe6, 0xfffbbffd)),
    10: ((0x46ef7d9dc0f6, 0x3ff7ffff), (0x1f877ca3e5de, 0x7ffbdfff)),
    11: ((0xbe8e1c87ff96, 0x3f7fffff), (0xbe9f5823fd96, 0x7ffbdfff)),
    12: ((0x4e667793ff0e, 0x37ffffff), (0x5e467333ff9c, 0x7ffbdfff)),
    15: ((0x4e667793ff0e, 0x37ffffff), (0x5e467333ff9c, 0x7ffbdfff)),
}
DEGREES = (35, 38, 12, 38, 30, 24, 18, 20, 66, 45, 51, 36, 48, None, None, 27)


def points(p, scale=1):
    q = [tuple(x*scale for x in v) for v in p]
    edges = hull(q)
    ranges = [range(min(r), max(r)+1) for r in zip(*q)]
    return [t for t in product(*ranges)
            if all(det(sub(v, u), sub(t, u)) >= 0 for u, v in edges)]


def coefficients(p):
    out = {}
    for m, c in TERMS.items():
        a = tuple(sum(x*y for x, y in zip(row, m)) for row in zip(*p))
        assert all(x % 6 == 0 for x in a)
        key = tuple(x//6 for x in a)
        out[key] = out.get(key, 0) + Z.from_dict({m: c})
    assert any(len(value) == 1 for value in out.values())
    assert set(p) <= set(out) <= set(points(p))
    return out


def matrix(p, coeff):
    cols, rows = points(p), points(p, 2)
    idx = {m: i for i, m in enumerate(rows)}
    M = [[0]*(2*len(cols)) for _ in rows]
    for (x, y), z in coeff.items():
        for j, (u, v) in enumerate(cols):
            r = M[idx[u+x, v+y]]
            if y != v:
                r[2*j] += (y-v)*z
            if x != u:
                r[2*j+1] += (u-x)*z
    return M


def bareiss(M):
    """Determinant up to sign, with row and column pivoting."""
    previous = Z.constant(1)
    S = [row[:] for row in M]

    def size(row):
        return sum(len(x) for x in row if x)

    while len(S) > 1:
        cols = list(map(size, zip(*S)))
        rows = list(map(size, S))
        _, r, c = min((rows[i]*cols[j]*len(v), i, j)
                      for i, row in enumerate(S) for j, v in enumerate(row) if v)
        pivot = S.pop(r)
        a = pivot.pop(c)
        for row in S:
            b = row.pop(c)
            for j, x in enumerate(pivot):
                if row[j] or (b and x):
                    z = a*row[j]-b*x
                    row[j] = z/previous if z else 0
        previous = a
    return S[0][0]


def indices(mask, bound):
    assert mask.bit_length() <= bound
    return [i for i in range(bound) if mask >> i & 1]


def minor(M, masks):
    rows = indices(masks[0], len(M))
    cols = indices(masks[1], len(M[0]))
    n = len(M[0])-3
    assert len(rows) == len(cols) == n
    A = [[M[i][j] for j in cols] for i in rows]
    h = bareiss(A)
    assert h and h.total_degree() == 6*n
    for at in ((1, 2, 3, 4, 5, 6), (3, 5, 2, -1, -4, 7)):
        mat = fmpz_mat([[int(v(*at)) if v else 0 for v in row] for row in A])
        assert abs(mat.det()) == abs(h(*at))
    return h/h.term_content()


def check(i, p):
    coeff = coefficients(p)
    if deck(p):
        assert i in (13, 14) and (6, 0) in coeff
        assert all((x == 0 and y in range(4)) or (x == 3 and y in (0, 1))
                   or (x, y) == (6, 0) for x, y in coeff)
        a, b, c, d = [coeff[0, j] for j in range(4)]
        g = (b*b-3*a*c).gcd(c*c-3*b*d)
        assert g and len(g) == 1
        print(i, "triple root gcd", g)
        return
    M = matrix(p, coeff)
    a, b = [minor(M, masks) for masks in MASKS[i]]
    g = a.gcd(b)
    assert g.total_degree() == DEGREES[i]
    constant, factors = g.factor()
    assert g == constant*prod(t**e for t, e in factors)
    assert all(t.total_degree() <= 6 and e > 0 for t, e in factors)
    degrees = sorted(t.total_degree() for t, e in factors)
    print(i, "minor size", len(M[0])-3, "gcd degree", g.total_degree(),
          "factor degrees", degrees)


if __name__ == "__main__":
    record()
    cases = list(classify())
    assert len(cases) == len(set(cases)) == 16
    for index, polygon in enumerate(cases):
        check(index, polygon)
