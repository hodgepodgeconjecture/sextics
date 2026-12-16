"""An ordinary crossing with nonzero protected trace on the six-term line.

All computations are over F_5 and Z/25. The critical point equations use
a Schur complement with unit pivots. The second calculation includes the
two nontrivial characters of the triple cover and all Picard directions.
"""
from math import comb

import numpy as np

from cyclic_genus_four import Curve, PIC, kernel, rank, vec
from small_denominator_bound import add, echelon, polynomial, source

E = (1, 0, 3, 0, 1, 1)
# V,P,X_1,Y,L,U,D and the coefficient of E in 7F.
SEED = np.array([
    2, 0, 0, 1, 2,  3, 0, 0, 1, 3,  1, 2, 2, 0, 4,  1, 3, 2, 0, 4,
    1, 0, 3,  1,  0, 1, 0, 0, 0, 1, 0,  0], dtype=np.int64)
START = (0, 5, 10, 15, 20, 23, 24, 31)
# Fix U and the coefficients 0,1,5,6 of D.
SLICE = [*range(23), 26, 27, 28]


def unpack(x):
    return tuple(x[i:j] for i, j in zip(START, START[1:]))


def factors(forms, monomial):
    i, j, k, h, m, n = monomial
    assert (2*i+n) % 3 == 0
    powers = (j, k, h, m, n, i, (2*i+n)//3)
    return powers, [v for v, d in zip(forms, powers) for _ in range(d)]


def multiply(parts, modulus):
    out = np.array([1], dtype=np.int64)
    for v in parts:
        out = np.convolve(out, v) % modulus
    return out


def restriction(x, modulus):
    forms = unpack(x)
    value = np.zeros(25, dtype=np.int64)
    jac = np.zeros((25, 31), dtype=np.int64)
    for monomial, c in (polynomial | {E: x[-1]}).items():
        powers, parts = factors(forms, monomial)
        value += c*multiply(parts, modulus)
        t = 0
        for start, v, d in zip(START, forms, powers):
            if d:
                df = c*d*multiply(parts[:t]+parts[t+1:], modulus) % modulus
                for i in range(len(v)):
                    jac[i:i+len(df), start+i] += df
            t += d
    return value % modulus, jac % modulus


def critical(x, modulus):
    value, jac = restriction(x, modulus)
    # Eliminate the first 24 slice variables using the first 24 equations.
    matrix = jac[:, SLICE].copy()
    for j in range(24):
        k = next(i for i in range(j, 24) if matrix[i, j] % 5)
        matrix[[j, k]] = matrix[[k, j]]
        matrix[j] = matrix[j]*pow(int(matrix[j, j]), -1, modulus) % modulus
        matrix[j+1:] = (matrix[j+1:]-matrix[j+1:, j, None]*matrix[j]) % modulus
    return np.concatenate([value, matrix[24, 24:]])


def check_binary():
    assert polynomial[E] == 5 and source == (3, 0, 0, 3, 0, 0)
    forms = unpack(SEED)
    assert tuple(forms[-1]) == (0, 1, 0, 0, 0, 1, 0)
    center = kernel(np.stack(forms[:4]))
    assert center.shape == (1, 5)
    assert rank(np.stack([center[0, i:i+3] for i in range(3)])) == 3
    value, jac = restriction(SEED, 5)
    assert not np.any(value) and rank(jac) == 24
    # For each partial omit the last monomial of its input and the last output row.
    cols = [j for i, k in zip(START, START[1:]) for j in range(i, k-1)]
    twisted = jac[:-1, cols]
    assert twisted.shape == (24, 24) and rank(twisted) == 22
    left = kernel(jac.T)[0]
    assert [left @ multiply(factors(forms, t)[1], 5) % 5 for t in (source, E)] == [2, 4]
    print('Binary rank 24, twisted kernel dimension 2. Source and E both raise rank to 25.')

    # The finite differences divided by five give the exact derivative modulo five.
    eq = critical(SEED, 25)
    assert not np.any(eq % 5)
    active = SLICE + [31]
    unit = np.eye(32, dtype=np.int64)
    diff = np.column_stack([((critical(SEED+5*unit[i], 25)-eq)//5) % 5 for i in active])
    assert diff.shape == (27, 27) and rank(diff) == 27
    Hess = diff[-2:, :-1] @ kernel(jac[:, SLICE]).T % 5
    assert np.array_equal(Hess, np.diag([3, 4]))
    correction = echelon(np.column_stack([diff, -eq//5]), True, 5)[0][:, -1]
    lifted = SEED.copy()
    lifted[active] += 5*correction
    assert not np.any(critical(lifted, 25))
    assert lifted[-1] == 20 and lifted[-1] != polynomial[E]
    # Remainder after dehomogenizing the binary forms at the first coordinate.
    ell, _, d = unpack(lifted)[-3:]
    rem = d.copy()
    for j in range(4, -1, -1):
        rem[j:j+3] = (rem[j:j+3]-rem[j+2]*pow(int(ell[2]), -1, 25)*ell) % 25
    assert rem.tolist() == [20, 0, 0, 0, 0, 0, 0]
    print('Critical Jacobian rank 27, Hessian diag(3,4). Lift has 7s = 20 mod 25.')
    print('D mod L is 20 mod 25. The lifted curve is embedded.')
    return lifted


def on_conic(c):
    # A=s^2, B=t^2, m=st. Canonical monomial order A,B,m,z.
    d = len(c)//2
    return {(d-i//2-i%2, i//2, i % 2, 0): int(v) for i, v in enumerate(c) if v}


class Triple(Curve):
    def __init__(self, x, modulus):
        v, p, a, b, ell, u, d = unpack(x)
        self.modulus = modulus
        self.relations = ({(1, 1, 0, 0): 1}, on_conic(d))
        self.sections = ({(0, 0, 0, 2): int(u[0])}, on_conic(v), on_conic(p),
                         on_conic(a), on_conic(b), self.mul(on_conic(ell), {(0, 0, 0, 1): 1}))
        self.prepare(polynomial | {E: int(x[-1])})
        assert not self.value

    def gamma_block(self, h):
        # The generator of the order-six action reduces to gamma inverse.
        return self.block(-h % 3, order=3)

    def reduce_cube(self, poly):
        return self.total(*(self.scale(self.mul({(i, j, k, l % 3): 1},
                                                *([self.relations[1]]*(l//3))), v)
                            for (i, j, k, l), v in poly.items()))

    def reduce(self, poly):
        return self.total(*({(i+k//2, j+k//2, k % 2, l): v}
                            for (i, j, k, l), v in self.reduce_cube(poly).items()))

    def vary_relation(self, slot, u):
        if slot == 7:
            return super().vary_relation(slot, u)
        # D may contain m. Reduce z^3 before differentiating in m^2.
        raw = self.reduce_cube(self.ambient)
        return self.reduce(self.total(*({add((i, j, k-2, l), u): v*(k//2)}
                                        for (i, j, k, l), v in raw.items() if k >= 2)))

    def jet(self, poly, h, order):
        # Coefficient after reducing z^3 = D + epsilon h. Every recursive
        # positive-order call uses at least one factor of h.
        if not order:
            return self.reduce(poly)
        terms = []
        for (i, j, k, l), v in poly.items():
            n = l//3
            for a in range(1, min(n, order)+1):
                r = self.mul({(i, j, k, l % 3): v*comb(n, a)},
                             *([self.relations[1]]*(n-a)), *([h]*a))
                terms.append(self.jet(r, h, order-a))
        return self.total(*terms)

    def obstruct(self, cols, vec1):
        data = [{} for _ in range(9)]
        for (slot, m), c in zip(cols, vec1):
            if c:
                data[slot][m] = int(c)
        assert not data[6] and data[8] == {PIC[0]: 1}
        h, rho = data[7:9]
        first, second = [[], []], [[], []]
        for f, g in zip(self.sections, data):
            a, b = self.local_parts(self.reduce(self.mul(rho, f)))
            a, b = self.total(a, g), self.total(b, g)
            forcing = self.total(self.jet(self.mul(rho, f), h, 1),
                                 self.reduce(self.mul(rho, a)),
                                 self.scale(self.reduce(self.mul(rho, rho, f)), 3))
            for store, pair in ((first, (a, b)), (second, self.local_parts(forcing))):
                for dest, part in zip(store, pair):
                    dest.append(part)

        def fermat(v):
            # Before reducing the source equations. The Hessian vanishes at five.
            return self.total(*(self.scale(self.mul(*([f]*5), g), 2)
                                for f, g in zip(self.sections, v)))

        errors = []
        for a, b in zip(first, second):
            assert not self.total(self.jet(self.ambient, h, 1), self.reduce(fermat(a)))
            errors.append(self.total(self.jet(self.ambient, h, 2),
                                     self.jet(fermat(a), h, 1), self.reduce(fermat(b))))
        assert errors[0] == errors[1]
        rows, _, mat = self.gamma_block(1)
        assert rank(mat) == 16 and rank(np.column_stack([mat, vec(errors[0], rows)])) == 17


def check_full(lifted):
    c = Triple(SEED, 5)
    _, _, zero = c.gamma_block(0)
    _, _, one = c.gamma_block(1)
    _, cols, two = c.gamma_block(2)
    assert [m.shape for m in (zero, one, two)] == [(25, 36), (21, 19), (23, 27)]
    assert [rank(m) for m in (zero, one, two)] == [24, 16, 20]
    lifted_matrix = Triple(lifted, 25).gamma_block(2)[2]
    assert not np.any((lifted_matrix-two) % 5)
    k = kernel(two)
    minor = kernel(two.T) @ lifted_matrix @ k.T
    assert not np.any(minor % 5) and rank(minor//5) == 3
    liftable = kernel(minor//5) @ k % 5
    # Use the three coordinate changes to kill variation of the conic.
    directions = kernel(liftable[:, [j for j, (i, _) in enumerate(cols) if i == 6]].T) @ liftable % 5
    assert directions.shape == (1, len(cols))
    c.obstruct(cols, directions[0])
    print('Full ranks 24,16,23. The remaining shift-two tangent has obstructed square.')


if __name__ == '__main__':
    check_full(check_binary())
