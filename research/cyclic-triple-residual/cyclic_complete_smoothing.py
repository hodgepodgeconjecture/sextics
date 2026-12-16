"""A second genus-73 seed and a nonzero sixth coefficient on the exact line."""
from collections import defaultdict
from itertools import product

import numpy as np

import cyclic_complete_intersection as ci
from small_denominator_bound import add, derivative, monomials, polynomial, sub, units

P = 17
CUBE = (0, 0, 3, 0, 0, 0)


def seed():
    z = ci.form
    forms = (
        z(z000110=1, z020000=7, z011000=15, z002000=7),
        z(z000002=1, z110000=15, z101000=12),
        z(z300000=1, z021000=7, z012000=7),
        z(z000300=1, z000030=2, z110001=6),
        z(z000220=6, z020110=9, z011110=12, z002110=9, z310000=8, z200002=8,
          z013000=10, z040000=5, z031000=2, z004000=5),
        z(z000004=1, z110002=2, z101002=5, z220000=1, z211000=2, z202000=3),
        z(z300000=1, z030000=14, z021000=1, z012000=4, z003000=6),
        z(z000300=1, z000030=9, z110001=11),
    )
    for f, d, h in zip(forms, ci.DEGREES, ci.CHARS):
        assert set(f) <= set(ci.terms(d, h))
    assert ci.phi(forms) == {m: c * pow(7, -1, P) % P for m, c in polynomial.items() if m != ci.E}
    return forms


def five_variables(d):
    for m in monomials(d, 5):
        yield m[:2] + (0,) + m[2:]


def check_smooth_sextic():
    # 7 F_- = 7 T^6 + b T^3 + c. At T != 0 eliminate T^3 by the T derivative.
    assert polynomial[add(CUBE, CUBE)] == 7
    assert all(m[2] in (0, 3, 6) for m in polynomial)
    c = {m: v for m, v in polynomial.items() if not m[2]}
    b = {sub(m, CUBE): v for m, v in polynomial.items() if m[2] == 3 and m != ci.E}
    h = defaultdict(int, {m: 28*v for m, v in c.items()})
    for m, v in ci.multiply(b, b).items():
        h[m] -= v
    # All five pure 21st powers lie in these two weight blocks.
    for f in (c, h):
        for w, size in ((ci.ZERO, 720), ((0, 0, 1), 730)):
            rows = [m for m in five_variables(21) if ci.weight(m) == w]
            index = {m: i for i, m in enumerate(rows)}
            pivots = {}
            for i in (0, 1, 3, 4, 5):
                df = derivative(f, i)
                for t in five_variables(16):
                    if ci.weight(sub(t, units[i])) != w:
                        continue
                    row = {index[add(t, m)]: int(r) % P for m, r in df.items() if r % P}
                    while row:
                        j = max(row)
                        v = row.pop(j)
                        if j not in pivots:
                            inv = pow(v, -1, P)
                            pivots[j] = {k: a*inv % P for k, a in row.items()}
                            break
                        for k, a in pivots[j].items():
                            val = (row.get(k, 0) - v*a) % P
                            if val:
                                row[k] = val
                            else:
                                row.pop(k, None)
            assert len(rows) == len(pivots) == size
    print('Smooth reduction of the five-term sextic at 17.')


def mixed(rows, forms, columns):
    basis = np.eye(len(columns), dtype=np.int64)
    return np.column_stack([ci.vector(rows, ci.pairing(forms, ci.unpack(columns, v))) for v in basis])


def integer_pairing(rows, a, b, count=8):
    # Keep integer representatives to see the first Hensel correction.
    coefficients = defaultdict(int)
    for i in range(count):
        for m, v in ci.multiply(a[i], b[i ^ 4]).items():
            coefficients[m] += v
    return ci.vector(rows, coefficients)


def check_smoothing(f):
    x, a, m = ci.block(f, ci.ZERO)
    y, b, n = ci.block(f, ci.EXTRA)
    z, c, o = ci.block(f, ci.DELTA)
    assert [ci.rank(d) for d in (m, n, o)] == [38, 25, 25]
    ci.check_trace(f, [ci.unpack(a, v) for v in ci.solutions(m)])
    target = ci.vector(y, {ci.E: 1})
    v = ci.unpack(b, ci.solutions(n, target))
    w = ci.unpack(c, ci.solutions(o, -ci.vector(z, ci.phi(v)) % P))
    # The equations for f + s v + s^2 w are divided by 1,s,s^2 before setting r=s^3=0.
    jac = np.block([
        [m, np.zeros((38, 56), dtype=np.int64)],
        [mixed(y, v, a), n, np.zeros_like(n)],
        [mixed(z, w, a), mixed(z, v, b), o],
    ])
    dr = np.concatenate([ci.vector(x, ci.pairing(v, w)), ci.vector(y, ci.phi(w)),
                         np.zeros(len(z), dtype=np.int64)])
    dt = np.array([-int(max(e) < 6 and e in polynomial) for e in x] + [0]*54, dtype=np.int64)
    assert jac.shape == (92, 108) and ci.rank(jac) == 91
    assert ci.rank(np.column_stack([jac, dt])) == 92
    augmented = np.column_stack([jac, dr])
    assert ci.rank(augmented) == 92
    print('Divided equations have rank 91, rising to 92 with either r or t.')

    base = np.array([int(polynomial.get(e, 0))*pow(7, -1, P**2) for e in x], dtype=np.int64)
    errors = np.concatenate([
        integer_pairing(x, f, f, 4) - base,
        integer_pairing(y, f, v) - target,
        integer_pairing(z, f, w) + integer_pairing(z, v, v, 4),
    ])
    assert not np.any(errors % P)
    correction = ci.solutions(augmented, -(errors // P) % P)
    assert correction[-1] == 14
    print('At t=5/7 the lift has r = 14*17 modulo 17^2, hence ord_17(s) = 1/3.')


def check_tangents(f):
    dimensions = defaultdict(int)
    for h in product(range(3), range(3), range(2)):
        _, cols, matrix = ci.block(f, h)
        image, koszul = ci.koszul_ranks(f, h, cols, matrix)
        key = h[::2]
        dimensions[key] += len(cols) - image - koszul
    assert dimensions == {(0, 0): 3, (0, 1): 0, (1, 0): 0, (1, 1): 0, (2, 0): 1, (2, 1): 0}
    print('At the reduction, only the invariant block and (2,0) survive modulo Koszul directions.')


def main():
    old = ci.P
    ci.P = P
    try:
        check_smooth_sextic()
        f = seed()
        ci.check_curve(f, lam=2, mu=9, c=6)
        check_smoothing(f)
        check_tangents(f)
    finally:
        ci.P = old


if __name__ == '__main__':
    main()
