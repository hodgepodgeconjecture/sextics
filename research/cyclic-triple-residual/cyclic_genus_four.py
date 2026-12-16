"""Exact genus-four curves on the protected sextic and their local Hilbert rings.

All polynomial keys are exponents of a,b,m,z. Negative a,b exponents are
allowed on the overlap of the two affine charts. Only the weight-four
rank lift needs precision beyond five. The other ranks are in the field of five.
"""
from collections import Counter, defaultdict
from itertools import product

import numpy as np
import sympy as sp

from small_denominator_bound import add, sub, monomials, echelon, polynomial, source

# W, Q, R, S in increasing b-degree. The curve has z^3=W, m^2=Q.
SEED = ((0, 2, 0, 4), (3, 0, 2), (2, 1, 2), (2, 4, 2))
LIFT = ((10, 22, 5, 14), (18, 15, 17), (2, 1, 7), (22, 9, 2))
ACT = (0, 0, 3, 4)
SLOTS = (2, 0, 0, 3, 3, 1, 0, 0)
PIC = ((-1, -1, 1, 1), (-1, -1, 0, 2), (-1, -2, 1, 2), (-2, -1, 1, 2))
ONE = (0, 0, 0, 0)


def weight(t):
    return sum(a*b for a, b in zip(t, ACT)) % 6


def basis(d):
    return [t for t in monomials(d, 4) if t[2] < 2 and t[3] < 3]


def binary(c):
    return {(len(c)-1-i, i, 0, 0): v for i, v in enumerate(c) if v}


def rank(mat):
    return len(echelon(mat, prime=5)[1])


def kernel(mat):
    reduced, piv = echelon(mat, True, 5)
    free = [i for i in range(mat.shape[1]) if i not in piv]
    result = np.eye(mat.shape[1], dtype=np.int64)[free]
    result[:, piv] = -reduced[:len(piv), free].T % 5
    assert not np.any(result @ mat.T % 5)
    return result


def vec(poly, keys):
    assert set(poly) <= set(keys)
    return np.array([poly.get(k, 0) for k in keys], dtype=np.int64)


def seeds():
    """Meet the two sides of the binary Fermat identity over F_5."""
    t = sp.Symbol('t')

    def poly(c):
        return sp.Poly(sum(v*t**j for j, v in enumerate(c)), t, modulus=5)

    def times(a, b):
        coeff = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                coeff[i+j] += x*y
        return tuple(x % 5 for x in coeff)

    def plus(a, b):
        assert len(a) == len(b)
        return tuple((x+y) % 5 for x, y in zip(a, b))

    quads = list(product(range(5), repeat=3))
    cubes = {q: times(q, times(q, q)) for q in quads}
    sixth = {r: times(c, c) for r, c in cubes.items()}
    pairs = defaultdict(list)
    for r in quads:
        for s in quads:
            pairs[plus(sixth[r], sixth[s])].append((r, s))
    diagonal = (1, 0, 0, 0, 0, 0, 1)
    for w in product(range(5), repeat=4):
        w2 = times(w, w)
        w4, factor = times(w2, w2), plus(w2, diagonal)
        for q, q3 in cubes.items():
            if not (q[1]**2-4*q[0]*q[2]) % 5:
                continue
            key = tuple(-c % 5 for c in plus(w4, times(q3, factor)))
            for r, s in pairs.get(key, ()):
                # The two branch divisors must be simple, including at infinity.
                if not any(w):
                    continue
                f = poly(w)*poly(q)
                if f.degree() < 4 or f.gcd(f.diff()).degree():
                    continue
                if not any(r) or not any(s) or not (r[2] or s[2]) or poly(r).gcd(poly(s)).degree():
                    continue
                # R:S separates the roots of Q iff Q is outside their pencil.
                if rank(np.array([q, r, s], dtype=np.int64)) == 3:
                    yield w, q, r, s


class Curve:
    def __init__(self, data, modulus):
        self.modulus = modulus
        w, q, r, s = map(binary, data)
        self.relations = (q, w)
        self.sections = ({(0, 0, 0, 2): 1}, r, s, {(1, 0, 1, 0): 1},
                         {(0, 1, 1, 0): 1}, {(0, 0, 1, 1): 1})
        assert all(weight(t) == SLOTS[i] for i, f in enumerate(self.sections) for t in f)
        assert rank(np.stack([vec(f, basis(2)) for f in self.sections])) == 6
        self.prepare(polynomial)

    def prepare(self, equation):
        self.ambient = self.substitute(equation)
        self.value = self.reduce(self.ambient)
        self.grad = []
        for i in range(6):
            unit = tuple(int(i == j) for j in range(6))
            partial = {sub(t, unit): c*t[i] for t, c in equation.items() if t[i]}
            self.grad.append(self.reduce(self.substitute(partial)))

    def scale(self, f, c):
        return {t: int(v*c) % self.modulus for t, v in f.items() if v*c % self.modulus}

    def total(self, *polys):
        d = defaultdict(int)
        for f in polys:
            for t, c in f.items():
                d[t] += c
        return self.scale(d, 1)

    def mul(self, *polys):
        d = {ONE: 1}
        for f in polys:
            tmp = defaultdict(int)
            for t, c in d.items():
                for u, v in f.items():
                    tmp[add(t, u)] += c*v
            d = self.scale(tmp, 1)
        return d

    def substitute(self, poly):
        return self.total(*(self.scale(self.mul(*(s for s, n in zip(self.sections, t)
                                                   for _ in range(n))), c)
                            for t, c in poly.items() if c % self.modulus))

    def reduce(self, poly):
        return self.total(*(self.scale(self.mul({(i, j, k % 2, l % 3): 1},
                                                *([self.relations[0]]*(k//2)),
                                                *([self.relations[1]]*(l//3))), c)
                            for (i, j, k, l), c in poly.items()))

    def vary_relation(self, slot, u):
        # Replace m^2 or z^3 by its binary form plus epsilon times u.
        step = (0, 0, 2, 0) if slot == 6 else (0, 0, 0, 3)
        k = slot - 4
        return self.reduce(self.total(*({add(sub(t, step), u): c*(t[k]//step[k])}
                                        for t, c in self.ambient.items() if t[k] >= step[k])))

    def local_parts(self, overlap):
        # psi_b - psi_a = overlap. No term of degree two has a,b both negative.
        assert all(i >= 0 or j >= 0 for i, j, _, _ in overlap)
        return ({t: -c for t, c in overlap.items() if t[1] >= 0},
                {t: c for t, c in overlap.items() if t[1] < 0})

    def linear(self, variations):
        return self.reduce(self.total(*(self.mul(g, v) for g, v in zip(self.grad, variations))))

    def column(self, slot, u):
        if slot < 6:
            return self.reduce(self.mul(self.grad[slot], {u: 1}))
        if slot < 8:
            return self.vary_relation(slot, u)
        parts = [self.local_parts(self.reduce(self.mul(f, {u: 1}))) for f in self.sections]
        first, second = map(self.linear, zip(*parts))
        assert first == second
        return first

    def block(self, h, order=6):
        rows = [u for u in basis(12) if weight(u) % order == h]
        cols = [(i, u) for i in range(8) for u in basis(3 if i == 7 else 2)
                if (weight(u)-SLOTS[i]) % order == h]
        cols.extend((8, u) for u in PIC if weight(u) % order == h)
        return rows, cols, np.column_stack([vec(self.column(*c), rows) for c in cols])

    def obstruction(self):
        # The weight-one vector has no first variation of either curve equation.
        _, cols, mat = self.block(1)
        tangent = next(v for v in kernel(mat) if v[-1] == 1)
        data = [{} for _ in range(9)]
        for (j, t), c in zip(cols, tangent):
            if c:
                data[j][t] = int(c)
        assert not data[6] and not data[7] and data[8] == {PIC[0]: 1}
        rho = data[8]
        first, second = [[], []], [[], []]
        for f, g in zip(self.sections, data):
            va, vb = self.local_parts(self.reduce(self.mul(rho, f)))
            va, vb = self.total(va, g), self.total(vb, g)
            # Use exp(epsilon rho) through order two, with 1/2 = 3 in F_5.
            forcing = self.total(self.mul(rho, va), self.scale(self.mul(rho, rho, f), 3))
            wa, wb = self.local_parts(self.reduce(forcing))
            for pair, store in (((va, vb), first), ((wa, wb), second)):
                for part, dest in zip(pair, store):
                    dest.append(part)
        assert all(not self.linear(v) for v in first)
        # The Hessian of 7F vanishes modulo five.
        q = self.linear(second[0])
        assert q == self.linear(second[1])
        rows, _, m = self.block(2)
        assert rank(m) == 8 and rank(np.column_stack([m, vec(q, rows)])) == 9


def check(data):
    base = Curve(data, 5)
    assert not base.value
    # The invariant binary equation has thirteen coefficients and thirteen inputs.
    binary_rows, _, _ = base.block(0)
    jac = np.column_stack([vec(base.column(i, (d-j, j, 0, 0)), binary_rows)
                           for i, d in ((7, 3), (6, 2), (1, 2), (2, 2)) for j in range(d+1)])
    assert jac.shape == (13, 13) and rank(jac) == 13
    sizes = []
    for h in range(6):
        rows, cols, m = base.block(h)
        gauge = sum((i-j) % 6 == h for i in ACT for j in ACT)
        sizes.append((len(rows), len(cols), gauge, rank(m)))
    assert sizes == [(13, 19, 6, 13), (11, 13, 1, 11), (11, 10, 2, 8),
                     (12, 17, 4, 12), (12, 14, 2, 11), (10, 9, 1, 8)]
    _, _, m = base.block(4)
    base.obstruction()
    piv = echelon(m, prime=5)[1]
    lifted = data
    modulus = 5
    for order in range(1, 5):
        error = vec(Curve(lifted, 5*modulus).value, binary_rows)
        assert not np.any(error % modulus)
        reduced, _ = echelon(np.column_stack([jac, -(error//modulus)]), True, 5)
        correction = iter(reduced[:, -1] % 5)
        lifted = tuple(tuple(x + modulus*int(next(correction)) for x in row) for row in lifted)
        if data == SEED and order == 1:
            assert lifted == LIFT
        modulus *= 5
        lift = Curve(lifted, modulus)
        assert not lift.value
        _, _, n = lift.block(4)
        assert not np.any((m-n) % 5)
        # Keep eleven unit pivots. Try each remaining column as the twelfth.
        for j in range(n.shape[1]):
            if j not in piv:
                det = int(sp.Matrix(n[:, [*piv, j]]).det())
                if det % modulus:
                    return order
    raise AssertionError(data)


def main():
    assert source == (3, 0, 0, 3, 0, 0)
    assert all(sum(a*b for a, b in zip(t, SLOTS)) % 6 == 0 for t in polynomial)
    assert {t: c % 5 for t, c in polynomial.items() if c % 5} == {
        tuple(6*int(i == j) for i in range(6)): 2 for j in range(6)}
    points = list(seeds())
    assert len(points) == len(set(points)) == 32 and SEED in points
    orders = Counter(check(data) for data in points)
    assert orders == {1: 24, 2: 7, 4: 1}
    print('First nonzero weight-four minors by 5-adic order:', dict(sorted(orders.items())))
    print('32 ordered seeds on the exact target. Each binary Jacobian has rank 13.')
    print('Ranks at five 13,11,8,12,11,8. Weight four rises to 12 in characteristic zero.')
    print('Each weight-one square is obstructed in weight two. Ranks 8 and 9.')


if __name__ == '__main__':
    main()
