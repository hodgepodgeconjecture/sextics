"""Intersection calculation on the Fermat Fano variety, and node tests.

Needs Python 3.10 or later, SymPy, PyYAML and python-flint.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations, product
from pathlib import Path

import sympy as sp
import yaml
from flint import nmod_mat

from cyclic_prym_line_trace import ZERO, ONE, arc, mul, poly, protected


def intersections():
    # Chern roots of the dual tautological plane. Projective lines convention.
    s, t, x = sp.symbols("s t x")
    H = s+t
    degree = 6

    def push(f):
        return sp.cancel((f.subs(x, s)-f.subs(x, t))/(s-t))

    def integral(f):
        # The four equations on Gr(2,6) have the following top Chern class.
        top = 36*s*t*(5*s+t)*(s+5*t)
        return sp.Poly((s-t)*top*f, s, t).nth(5, 4)

    marked = x*(x+2*H+s)*(x+2*H+t)
    assert sp.expand(push(marked)-12*H**2) == 0
    normal = 2*x-H
    diagonal = push(normal*x**4)
    assert sp.expand(diagonal-s**4-t**4) == 0
    assert integral(diagonal) == -180
    assert integral(diagonal)/degree == -30
    # Independent check by multiplying with h_1^2 h_2^2 in the pair formula.
    plucker_degree = integral(H**4)
    mixed = sp.Poly(H**2*(5*s+t)*(s+5*t), s, t).nth(2, 2)
    assert plucker_degree == mixed*degree**2-30*degree == 2052
    print('contact push 12 H^2, diagonal -30, Pluecker degree', plucker_degree)


def labels():
    # Read the six mixed exponents directly in record order.
    xs = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    root = Path(__file__).resolve().parents[2]
    path = root/'data/cyclic-triple-residual/instance.rec'
    F = sp.sympify(yaml.safe_load(path.read_text())['F'], locals=dict(zip(map(str, xs), xs)))
    terms = sp.Poly(7*(F-sum(x**6 for x in xs))/5, *xs).as_dict()
    assert len(terms) == 6 and set(terms.values()) == {1}
    return list(terms)


def polarizations(terms):
    a, b, _ = arc()
    A = [a[0], a[1], ONE, a[2], ZERO, a[3]]
    B = [b[0], b[1], ZERO, b[2], ONE, b[3]]
    z = poly([0, 1])
    p = 2+z+z**5+z**13

    def quadratic(exponents):
        q = [ONE]+[ZERO]*6
        for i, n in enumerate(exponents):
            for _ in range(n):
                q = [mul(r, A[i])+mul(s, B[i]) for r, s in zip(q, [ZERO]+q)]
        # M/7 and half of its middle coefficient.
        return 3*q[2], 4*q[3], 3*q[4]

    terms_q = [quadratic(e) for e in terms]
    pure = tuple(sum((v[i] for v in terms_q), ZERO)*(-1)
                 - (2*p if not i else ZERO) for i in range(3))
    # Also evaluate the three Fermat terms from divided binomial coefficients.
    for j, c in [(2, 3), (3, 2), (4, 3)]:
        value = ZERO
        for x, y in zip(A, B):
            term = ONE
            for h in range(6):
                term = mul(term, y if h < j else x)
            value = value+c*term
        assert pure[j-2] == value

    counts = []
    for i, j in combinations(range(6), 2):
        wedge = mul(A[i], B[j])-mul(B[i], A[j])
        assert wedge[0] or wedge[1]
        if 2 in (i, j):
            continue

        def polar(q):
            return (2*mul(q[0], mul(B[i], B[j]))
                    - mul(q[1], mul(A[i], B[j])+mul(A[j], B[i]))
                    + 2*mul(q[2], mul(A[i], A[j])))

        rows = [[int(v[h]) for h in range(8)] for v in map(polar, [pure]+terms_q)]
        assert nmod_mat(rows, 5).rank() == 7
        counts.append(nmod_mat([r[:7] for r in rows], 5).rank())
    assert len(counts) == 10
    print('ten spatial polar ranks 7 through order 7, through order 6:', counts)


def characters(terms):
    def wanted(m):
        i, _, k, l, h, n = m
        return sum(m) % 6 == 0 and (2*i+3*l+3*h+n) % 6 == 0 and k % 3 != 0

    primitive = [m for m in product(range(1, 6), repeat=6) if wanted(m)]
    top = [m for m in primitive if sum(m) == 12]
    assert len(primitive) == 372 and len(top) == 67
    assert all(protected(tuple(x-1 for x in m)) for m in top)

    def killed(m, d):
        # The two excluded coordinates may be padded out to a spatial pair.
        return any((sign*m[2]-1-s[2]) % d == 0
                   and sum((sign*x-1-y) % d != 0 for x, y in zip(m, s)) <= 2
                   for sign in (1, -1) for s in terms+[(0,)*6])

    for d, target in [(2, (67, 372)), (3, (67, 364)), (6, (28, 104))]:
        sizes = tuple(sum(killed(m, d) for m in rows) for rows in (top, primitive))
        assert sizes == target
        print('rotation orders dividing', d, 'covered characters', sizes)
    assert killed((4, 1, 1, 4, 1, 1), 6)


if __name__ == '__main__':
    intersections()
    monomials = labels()
    polarizations(monomials)
    characters(monomials)
