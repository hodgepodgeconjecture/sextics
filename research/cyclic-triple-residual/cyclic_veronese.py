"""Exact Veronese incidence, trace, and deformation tests in the protected sector."""
from collections import defaultdict
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from cyclic_two_parameter_simplicity import MIXED, layers
from cyclic_five_direction_growth import rank
from small_denominator_bound import add, monomials, weight

# In order u,v,T,x,y,w these are a^2, bc, b^2, c^2, ab, ac.
M = ((2, 0, 0), (0, 1, 1), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1))
p, q = sp.symbols('p q')
powers = [p, q+1, q, 1, p+q, p+1]
P = tuple(map(int, '220002'))
Q = tuple(map(int, '000123'))
LABELS = [(0, 0, 3, 1, 2, 0), (3, 0, 0, 1, 2, 0)]
SUBGROUP = {(0, 0, 0), (0, 2, 4), (0, 4, 2)}
BASE = [tuple(map(int, s)) for s in '020400 040200 110031 200202 220002 303000'.split()]
VELOCITIES = [{tuple(map(int, s[1:])): int(s[0]+'1') for s in words.split()} for words in (
    '-040200 -110031 +020040 +040110',
    '-220002 -013200 +000123 -103011',
    '+310200 -020400 -040020 +303000',
)]


def scale(m, n):
    return tuple(x*n for x in m)


def restrict(m):
    return tuple(map(int, np.array(m) @ np.array(M)))


def residue(m):
    return tuple(i % 6 for i in m)


def plus(i, j):
    return residue(add(i, j))


def character(m):
    return residue(restrict(m))


def trace():
    a, b, c = sp.symbols('a b c')
    xyz = (a, b, c)
    values = [sp.prod(x**k for x, k in zip(xyz, m)) for m in M]
    g = a**6+b**6+c**6
    h = p*a**6+q*b**6+c**6
    assert sp.expand(sum(z*f**6 for z, f in zip(powers, values))-g*h) == 0
    # Remove the two pivot rows u,T. Factor one nonzero coordinate scale
    # out of each remaining row and use six times both parameter derivatives.
    rows = []
    for i in (3, 1, 5, 4):
        v = values[i]
        z = sp.sympify(powers[i])
        rows.append([v, sp.diff(z, p)*v/z, sp.diff(z, q)*v/z,
                     c**5*sp.diff(v, b)-b**5*sp.diff(v, c)])
    det = sp.factor(sp.Matrix(rows).det())
    den = (p+1)*(p+q)*(q+1)
    expected = a*b*c**3*((1-p)*c**6+(2-p-q)*b**6)
    assert sp.cancel(den*det/a - expected) == 0
    for m, result in zip(LABELS, (p-1, 1-q)):
        f = expected*sp.prod(x**k for x, k in zip(xyz, restrict(m)))
        remainder = sp.rem(f, g, c)
        assert sp.Poly(remainder, a, b, c).coeff_monomial(a**9*b**9*c**5) == result
    assert set(MIXED) & set(BASE) == {(1, 1, 0, 0, 3, 1), (3, 0, 3, 0, 0, 0)}
    assert all(weight(m) == (0, 0, 0) and character(m) in SUBGROUP for m in BASE)
    assert [m for m in layers()[0] if character(m) in
            {plus((2, 2, 2), u) for u in SUBGROUP}] == LABELS
    print('Verified the Veronese identity, trace factors p-1 and 1-q, and two-label sector.')


def blocks():
    # Jacobian of F_0(phi) - gh, varying every quadric and both sextics.
    rows = defaultdict(list)
    cols = defaultdict(list)
    for r in monomials(12, 3):
        rows[residue(r)].append(r)
    for m, z in zip(M, powers):
        for b in M:
            r = add(scale(m, 5), b)
            cols[residue(r)].append({r: 6*z})
    for coeffs in ((p, q, 1), (1, 1, 1)):
        for b in monomials(6, 3):
            cols[residue(b)].append({add(b, scale(m, 3)): -z
                                     for m, z in zip((M[0], M[2], M[3]), coeffs)})
    assert sum(map(len, rows.values())) == 91 and sum(map(len, cols.values())) == 92
    for w, labels in rows.items():
        matrix = sp.zeros(len(labels), len(cols[w]))
        for j, col in enumerate(cols[w]):
            for r, v in col.items():
                matrix[labels.index(r), j] = v
        yield w, matrix


def incidence():
    ranks = {w: (a.rows, a.cols, a.rank()) for w, a in blocks()}
    assert [sum(t[i] for w, t in ranks.items() if w in SUBGROUP)
            for i in range(3)] == [12, 18, 12]
    assert sum(v[2] for v in ranks.values()) == 74
    kernel = {w for w, (_, n, r) in ranks.items() if r < n}
    cokernel = {w for w, (n, _, r) in ranks.items() if r < n}
    assert kernel == {(0, 0, 0)} | {residue(tuple(x-y for x, y in zip(i, j)))
                                    for i in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
                                    for j in ((1, 0, 0), (0, 1, 0), (0, 0, 1))}
    assert {character(m) for m in MIXED} & cokernel == {(1, 2, 3)}
    assert ranks[1, 2, 3] == (3, 2, 2)
    assert not {plus(i, j) for i in kernel for j in kernel} & cokernel
    assert not {plus(i, j) for i in kernel for j in set(ranks)-cokernel} & {
        (2, 2, 2), (4, 4, 4)}
    for move in VELOCITIES:
        assert all(weight(m) == (0, 0, 0) and character(m) not in cokernel for m in move)
    # In this weight neither a second-order ambient correction nor any
    # product involving a free first-order kernel term can contribute.
    bad = (5, 4, 3)
    move = VELOCITIES[1]
    assert ranks[bad] == (1, 0, 0)
    assert all(character(m) != bad for m in monomials(6) if weight(m) == (0, 0, 0))
    assert all(plus(i, j) != bad for i in kernel for j in kernel | set(map(character, move)))
    assert [pair for pair in combinations_with_replacement(move, 2)
            if plus(*map(character, pair)) == bad] == [(P, Q)]
    assert restrict(P) == (6, 2, 4) and restrict(Q) == (5, 2, 5)
    a, b, c = sp.symbols('a b c')
    g, h = a**6+b**6+c**6, p*a**6+q*b**6+c**6
    dx, dw = -(q-1)*b**2/(6*(p-q)), -b**2/(6*(p+1))
    dg, dh = b**2*c**4/(p-q), -q*b**2*c**4/(p-q)
    assert sp.cancel(a**6*b**2*c**4 + 6*c**10*dx - h*dg - g*dh) == 0
    assert sp.cancel(a**5*b**2*c**5 + 6*(p+1)*(a*c)**5*dw) == 0
    cross = 2*a**5*b**2*c**3*dw + a**5*b**2*c**3*dx
    assert sp.cancel(cross + a**5*b**4*c**3*(p-1)*(q+1)/(6*(p+1)*(p-q))) == 0
    print('Incidence ranks 12/12 and 74/91. Verified the unavoidable weight 543 term.')


def arithmetic():
    first, middle, last = layers()

    def matrices(left, right):
        pos = {m: j for j, m in enumerate(right)}
        result = np.zeros((3, len(left), len(right)), dtype=np.int64)
        for k, move in enumerate(VELOCITIES):
            for i, m in enumerate(left):
                for n, c in move.items():
                    r = add(m, n)
                    if r in pos:
                        result[k, i, pos[r]] = c
        return result

    up, down = matrices(first, middle), matrices(middle, last)
    tests = [np.vstack(up), np.hstack(down).T]
    remaining = list(range(119))
    for i, expected in enumerate((62, 24, 4, 2, 0)):
        r, pivots = sp.Matrix(tests[i % 2][:, remaining]).rref()
        singles = {j for k, j in enumerate(pivots) if sum(x != 0 for x in r.row(k)) == 1}
        remaining = [j for k, j in enumerate(remaining) if k not in singles]
        assert len(remaining) == expected
    rng = np.random.default_rng(42)
    witness = sum(np.kron(up[i] @ down[j], rng.integers(0, 2, (26, 41)))
                  for i, j in combinations_with_replacement(range(3), 2))
    assert rank(witness, 101) == rank(witness, 109) == 1066
    print('The three velocities pass both arithmetic tests at Fermat.')


if __name__ == '__main__':
    trace()
    incidence()
    arithmetic()
