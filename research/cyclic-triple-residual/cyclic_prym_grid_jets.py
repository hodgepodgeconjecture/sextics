"""Jet obstructions for the Fermat endpoint grids. OpenAI Codex assisted."""

from itertools import combinations, product

import numpy as np
import sympy as sp
from flint import nmod_mat

from cyclic_prym_endpoint_grid import PRIME, U, W, X, Y, Z, binary, lift_cubic, quartics
from small_denominator_bound import polynomial


DEGREES = (2, 4, 3, 3)
MONS = {d: [m for m in product(range(d+1), repeat=3) if sum(m) == d]
        for d in range(-2, 7)}


def mat(a):
    return nmod_mat(a.tolist(), PRIME)


def kernel(a):
    v, k = mat(a).nullspace()
    rows = np.array(v.tolist(), dtype=np.int64)[:, :k].T
    assert k + mat(a).rank() == a.shape[1] and not np.any(a @ rows.T % PRIME)
    return rows


def poly(f):
    return sp.Poly(f, X, Y, Z, modulus=PRIME)


def coeff(f, d):
    return np.array([int(f.coeff_monomial(m)) % PRIME for m in MONS[d]], dtype=np.int64)


def mon(m):
    return X**m[0]*Y**m[1]*Z**m[2]


def multiply(g, d):
    # Columns give the degree-d part of the endpoint ideal.
    return np.array([coeff(f*poly(mon(m)), d) for f, e in zip(g, DEGREES)
                     for m in MONS[d-e]]).T


def unpack(row, d):
    # Row entry i multiplies generator i and varies generator i xor 1.
    result = []
    for e in DEGREES:
        basis = MONS[d-e]
        result.append(poly(sum(int(x)*mon(m) for x, m in zip(row, basis))))
        row = row[len(basis):]
    assert not len(row)
    return result


def polar(a, b):
    return sum(f*b[i ^ 1] for i, f in enumerate(a))


def endpoint(side, data):
    frame = tuple(c*X + b*Y + a*Z for a, b, c in data[1:])
    r = binary(data[0] + (1,))
    h = sum(binary(v)**6 for v in data[1:]).exquo(r)
    f = poly(sum(x**6 for x in frame))
    p, a, b = map(poly, (X*Z-Y**2, lift_cubic(r), lift_cubic(h)))
    q = (f-a*b).exquo(p)
    generators = (p, q, a, b)
    matrices = {d: multiply(generators, d) for d in range(2, 7)}
    assert [mat(m).rank() for m in matrices.values()] == [1, 5, 13, 21, 28]
    quotient = {d: kernel(matrices[d].T) for d in (2, 3, 4)}

    def reduce(f, d):
        return quotient[d] @ coeff(f, d) % PRIME

    # Unique degree-four preimages of the two quartic coefficients.
    lifts = []
    for j in quartics(side, *frame):
        row, = kernel(np.column_stack((matrices[4], -coeff(poly(j), 4))))
        row = row*pow(int(row[-1]), -1, PRIME) % PRIME
        lifts.append(unpack(row[:-1], 4))
    x, y, z = frame
    blocks = list(map(poly, (x*x, x*y) if side == "U" else (x*y, y*z)))
    block_rows = np.array([reduce(v, 2) for v in blocks])
    assert mat(block_rows).rank() == 2
    smaller = kernel(block_rows)

    # The four syzygies include two Koszul ones. The product test selects
    # two independent classes modulo these, without fixing a preferred basis.
    syz = [unpack(row, 5) for row in kernel(matrices[5])]
    assert len(syz) == 4
    for pair in combinations(syz, 2):
        i, j = pair
        sq = np.array([reduce(polar(k, l), 4) for k, l in ((i, i), (i, j), (j, j))]).T
        if mat(sq).rank() < 2:
            continue
        (aa, ab, bb), = kernel(sq)
        # Pure squares in these coordinates have middle term twice the product.
        assert (4*aa*bb - ab*ab) % PRIME
        break
    else:
        raise AssertionError("no quadratic test")

    mixed = np.array([[reduce(polar(k, h), 3) for h in lifts] for k in pair])
    lin = np.array([[reduce(l*b, 3) for b in blocks] for l in map(poly, (X, Y, Z))])
    second = np.array([[smaller @ reduce(polar(h, k), 2) % PRIME for k in lifts]
                       for h in lifts])
    products = np.array([[reduce(b*c, 4) for c in blocks] for b in blocks])
    return mixed, lin, second, products


def verify_terms():
    u, v, t, x, y, w = sp.symbols("u v T x y w")
    F = sum(z**6 for z in (u, v, t, x, y, w))
    S = u**3*t**3
    for f, g in zip(quartics("U", u, v, t), (x*y, y*w)):
        S += f*g
    for f, g in zip(quartics("W", x, y, w), (u*u, u*v)):
        S += f*g
    assert dict(sp.Poly(7*F+5*S, u, v, t, x, y, w).terms()) == polynomial


def replay():
    verify_terms()
    left = [endpoint("U", row) for row in U]
    right = [endpoint("W", row) for row in W]
    print("20 endpoints, ranks 1 5 13 21 28 and nonsquare kernel lines")
    seen = first = last = 0
    for l, r in product(left, right):
        # Cross terms in (3,3) from six variables at each end.
        a = np.einsum("aij,bik->abjk", l[0], r[1]).reshape(6, 25)
        b = np.einsum("aij,bik->bajk", l[1], r[0]).reshape(6, 25)
        assert mat(np.vstack((a, b)) % PRIME).rank() == 12
        # Remaining even terms in (2,4) and (4,2), up to a factor 2.
        small = np.einsum("ija,ijb->ab", l[2], r[3]) % PRIME
        large = np.einsum("ija,ijb->ab", r[2], l[3]) % PRIME
        assert np.any(small) or np.any(large)
        first += int(np.any(small))
        last += int(np.any(large))
        seen += 1
    assert (seen, first, last) == (100, 100, 98)
    print(seen, "pairs of rank 12, nonzero even terms", first, last)


if __name__ == "__main__":
    replay()
