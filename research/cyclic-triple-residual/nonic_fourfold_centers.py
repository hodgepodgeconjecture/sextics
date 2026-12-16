"""Classify curve centers of multiplicity at least four on the fixed sextic surface."""
from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from nonic_base_denominators import CHARACTER, F, VARIABLES, algebra, base_family, quadratic_columns
from nonic_global_test import W
from nonic_transverse_cubic import macaulay, mod101


def jet_matrix(denominators, coordinate, replacement, order):
    """Expand around a line by translating its defining linear coordinate."""
    X, x, y, a, z = VARIABLES
    normal = VARIABLES.index(coordinate)
    rows = defaultdict(lambda: [0]*len(denominators))
    for j, d in enumerate(denominators):
        for m, value in d.terms():
            for k in range(min(m[normal]+1, order-m[0]-m[4])):
                other = list(m)
                other[normal] = k
                # All the one-parameter substitutions used here shift by a multiple of a.
                other[3] += m[normal]-k
                rows[tuple(other)][j] += value*comb(m[normal], k)*replacement**(m[normal]-k)
    return sp.Matrix([rows[m] for m in sorted(rows)])


def polynomial_condition(matrix, t):
    """Clear each rational dual witness and take the gcd of its affine obstructions."""
    directions = matrix[:, 1:]
    kernel = DomainMatrix.from_Matrix(directions.T).to_field().nullspace().to_Matrix()
    constraints = []
    for row in kernel.tolist():
        denominator = sp.lcm([sp.denom(sp.cancel(v)) for v in row])
        witness = sp.Matrix([[sp.cancel(denominator*v) for v in row]])
        assert all(sp.cancel(v) == 0 for v in witness*directions)
        value = sp.Poly(sp.cancel((witness*matrix[:, 0])[0]), t)
        if not value.is_zero:
            constraints.append(value)
    return sp.gcd_list([v.as_expr() for v in constraints])


def algebraic_ranks(matrix, t, factor):
    field = sp.QQ.alg_field_from_poly(sp.Poly(factor, t), alias='r')
    def evaluate(entry):
        value = field.zero
        for c in sp.Poly(entry, t).all_coeffs():
            value = value*field.unit + field.convert(c)
        return value
    reduced = DomainMatrix([[evaluate(v) for v in row] for row in matrix.tolist()], matrix.shape, field)
    return reduced[:, 1:].rank(), reduced.rank()


def normal_coefficients(denominators):
    X, x, y, a, z = VARIABLES
    return [sp.Poly(d.diff(X).as_expr().subs({X: 0, z: 0}), x, y, a) for d in denominators]


def quadratic_center_condition(denominators):
    """If h is divisible by (x^2-A y^2-B ya-C a^2)^3, constrain A, B, C."""
    X, x, y, a, z = VARIABLES
    A, B, C = sp.symbols('A B C')
    terms = [m for m in algebra.monomials(8, n=3) if m[0] % 2 == 0]
    hs = normal_coefficients(denominators)
    matrix = sp.Matrix([[h.coeff_monomial(m) for m in terms] for h in hs])
    directions, pivots = matrix[1:, :].rref()
    assert len(pivots) == 14
    free = [i for i in range(len(terms)) if i not in pivots]
    identity = sp.eye(len(terms))
    quotient = identity[:, free]-identity[:, list(pivots)]*directions[:len(pivots), free]
    conic = x**2-A*y**2-B*y*a-C*a**2
    cubics = [sp.Poly(conic**3*m, x, y, a) for m in (x**2, y**2, y*a, a**2)]
    products = sp.Matrix([[h.coeff_monomial(m) for m in terms] for h in cubics])*quotient
    origin = matrix[0, :]*quotient
    j = next(j for j, c in enumerate(origin) if c)
    columns = [products[:, i]-origin[i]/origin[j]*products[:, j] for i in range(products.cols) if i != j]
    columns.sort(key=lambda col: sum(len(sp.Poly(v, A, B, C).terms()) for v in col))
    minors = DomainMatrix.from_Matrix(sp.Matrix.hstack(*columns).applyfunc(sp.expand))
    generators = []
    for indices in combinations(range(minors.shape[1]), 4):
        det = minors.domain.to_sympy(minors.extract(range(4), indices).det())
        if det:
            generators.append(sp.Poly(det, A, B, C, domain=sp.QQ).primitive()[1].as_expr())
            # Compress the same ideal regularly to keep the Groebner calculation small.
            if len(generators) in (1, 2, 5, 12, 24) or len(generators) % 30 == 0:
                generators = list(sp.groebner(generators, B, A, C, order='grevlex'))
    basis = sp.groebner(generators, B, A, C, order='lex', domain=sp.QQ)
    remaining = C*(C-1)*(C**2+C+1)*(125*C**4+1332834*C**3-6001128*C**2+250*C+666417)
    assert list(basis) == [B, A, sp.Poly(remaining, C).monic().as_expr()]
    return sp.factor(remaining)


def branch_curves(denominators):
    X, x, y, a, z = VARIABLES
    c = x**6+y**6+a**6
    delta = sp.Poly((sp.Rational(5, 7)*x*y*a)**2-4*c, x, y, a)
    remainders = [h.rem(delta) for h in normal_coefficients(denominators)]
    terms = sorted(set().union(*(r.monoms() for r in remainders)))
    matrix = sp.Matrix([[r.coeff_monomial(m) for m in terms] for r in remainders])
    assert (matrix[1:, :].rank(), matrix.rank()) == (14, 15)
    assert sp.Rational(25, 196)**3 != 27

    # On F=0 the ideal of the ramified Fermat curve is (X,w,z). The monic
    # relation in x gives a free basis over the polynomial ring in the other variables.
    f = sp.Poly(F, x)
    remainders = [sp.Poly(sp.Poly(d.as_expr(), x).rem(f).as_expr(), X, x, W, y, a, z) for d in denominators]
    terms = sorted(set().union(*(r.monoms() for r in remainders)))
    low = [m for m in terms if m[0]+m[2]+m[5] < 3]
    matrix = sp.Matrix([[r.coeff_monomial(m) for m in low] for r in remainders])
    assert (matrix[1:, :].rank(), matrix.rank()) == (20, 21)


def global_decic_test(matrix, t, decic, changes):
    root = 52
    assert sp.Poly(decic, t).is_irreducible and decic.subs(t, root) % 101 == 0
    assert sp.diff(decic, t).subs(t, root) % 101 != 0
    reduced, pivots = algebra.echelon(mod101(matrix.subs(t, root)), True)
    free = [i for i in range(matrix.cols) if i not in pivots]
    kernel = np.zeros((matrix.cols, len(free)), dtype=np.int64)
    kernel[free] = np.eye(len(free), dtype=np.int64)
    kernel[pivots] = -reduced[:len(pivots), free] % 101
    assert len(pivots) == 21 and kernel[0].any()
    data, _, _ = quadratic_columns()
    rows, pivots = algebra.echelon(data)
    assert len(pivots) == 21
    a, b = np.triu_indices(60)
    forms = np.zeros((21, 60, 60), dtype=np.int64)
    forms[:, a, b] = forms[:, b, a] = rows[:21]*np.where(a == b, 1, 51) % 101
    inclusion = mod101(changes)@kernel % 101
    assert len(algebra.echelon(inclusion)[1]) == 7
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        assert macaulay(inclusion.T@forms@inclusion % 101, 3, binary, path/'rows') == (84, 84)


def main():
    changes, denominators = base_family()
    X, x, y, a, z = VARIABLES
    t = sp.Symbol('t')
    branch_curves(denominators)
    matrix = jet_matrix(denominators, y, t, 4)
    decic = 21*t**10+20*t**7-70*t**6-45*t**5+105*t**4+10*t-14
    obstruction = sp.Poly(polynomial_condition(matrix, t), t).monic()
    assert obstruction == sp.Poly(t*(t**6-1)**4*decic, t).monic()
    factors = (t, t-1, t+1, t**2-t+1, t**2+t+1)
    for factor, ranks in zip((*factors, decic), ((20, 21), (19, 20), (19, 20), (19, 20), (19, 20), (21, 21))):
        assert algebraic_ranks(matrix, t, factor) == ranks
    global_decic_test(matrix, t, decic, changes)
    print('The ten algebraic slopes fail the global cubic span test, rank 84 of 84.', flush=True)
    print('Necessary binary quadratic coefficient equation:', quadratic_center_condition(denominators), flush=True)
    octic = 125*t**8+1332834*t**6-6001128*t**4+250*t**2+666417
    assert sp.Poly(octic, t).is_irreducible
    matrix = jet_matrix(denominators, x, t, 4)
    for factor, ranks in zip((*factors, octic), ((18, 18), (22, 23), (22, 23), (22, 23), (22, 23), (23, 24))):
        assert algebraic_ranks(matrix, t, factor) == ranks
    print('Every mixed line and every irreducible conic is excluded as an order-four center.', flush=True)


if __name__ == '__main__':
    main()
