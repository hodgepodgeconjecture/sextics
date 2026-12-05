"""Check the fixed surface, ordinary double locus and a source-sensitive transverse cubic."""
from itertools import combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

import numpy as np
import sympy as sp

from nonic_base_denominators import A, F, VARIABLES, algebra, base_family, cover, quadratic_columns, write_rows
from nonic_global_test import W, base_poly


def fixed_surface(denominators):
    X, x, y, a, z = VARIABLES
    plane = {X: 0, z: 0}
    _, c, beta = cover(F)
    c0, b0 = (f.as_expr().subs(plane) for f in (c, beta))
    assert c0 == x**6 + y**6 + a**6 and b0 == sp.Rational(5, 7)*x*y*a
    assert F.subs(plane) == W**6 + b0*W**3 + c0
    assert sp.Rational(5, 7)**6 != 6**3*2**3
    assert all(d.as_expr().subs(plane) == d.diff(z).as_expr().subs(plane) == 0 for d in denominators)
    normals = [sp.Poly(d.diff(X).as_expr().subs(plane), x, y, a) for d in denominators]
    def functional(h):
        return (h.coeff_monomial(a**8)+h.coeff_monomial(y**6*a**2)
                +sp.Rational(42, 5)*h.coeff_monomial(x**2*y*a**5)+h.coeff_monomial(x**6*a**2))
    assert list(map(functional, normals)) == [222139]+[0]*27
    h = normals[0]
    k = sp.Poly(denominators[0].as_expr().diff(z, 2).subs(plane)/2, x, y, a)
    branch = sp.Poly(c0*(b0**2-4*c0), x, y, a)
    assert h.is_sqf and h.gcd(k).total_degree() == h.gcd(branch).total_degree() == 0
    print('Normal coefficient functional:', functional(h), 'on the origin and zero on all 27 directions.', flush=True)


def multiplicity_chart(denominators, coordinate, order):
    terms = sorted(set().union(*(d.monoms() for d in denominators)))
    indices = (0, coordinate, 4)
    low = [m for m in terms if sum(m[i] for i in indices) < order]
    matrix = sp.Matrix([[d.coeff_monomial(m) for d in denominators] for m in low])
    kernel = matrix.nullspace()
    anchor = next(j for j, v in enumerate(kernel) if v[0])
    origin = kernel[anchor]/kernel[anchor][0]
    return sp.Matrix.hstack(origin, *(v-v[0]*origin for j, v in enumerate(kernel) if j != anchor))


def local_cubic(denominators, chart):
    X, x, y, a, z = VARIABLES
    point = sp.Matrix([1]+[1+j % 3 for j in range(1, chart.cols)])
    d = sum((v*f for v, f in zip(chart*point, denominators)), base_poly(0))
    normal = {}
    for (i, j, k, l, m), v in d.terms():
        assert i+l+m >= 3
        if i+l+m == 3:
            term = (i, m, l)
            normal[term] = normal.get(term, 0)+v*x**j*y**k
    assert set(normal) == {(1, 0, 2), (0, 2, 1), (2, 1, 0)}
    p, q, r = [normal[m] for m in ((1, 0, 2), (0, 2, 1), (2, 1, 0))]
    assert sp.expand(p-(6441881*x**6-1555528*y**6)/15) == 0
    assert q == -26502*x*y**5 and sp.expand(r-126*x*y*(x**4+y**4)) == 0
    u, v, t = sp.symbols('u v t')
    cubic = p*u*t**2+q*v**2*t+r*u**2*v
    functional = {(1, 1, 1): 1, (3, 0, 0): -2*q/r, (0, 3, 0): -2*p/q, (0, 0, 3): -2*r/p}
    def evaluate(poly):
        return sp.cancel(sum(c*functional.get(m, 0) for m, c in sp.Poly(poly, u, v, t).terms()))
    for axis in (u, v, t):
        for multiplier in (u, v, t):
            assert evaluate(multiplier*cubic.diff(axis)) == 0
    assert sp.Matrix(list(normal)).det() in (-9, 9)
    source_value = evaluate(A.subs(X, u))
    assert sp.cancel(source_value+2*q*y**3/r) == 0 and source_value.subs({x: 1, y: 1}) == sp.Rational(631, 3)
    # Its Weierstrass model has B=(4pqr)^2. After dividing pqr by y^6 the
    # remaining binary form has order at most two, also after pullback to C.
    minimal = sp.Poly(sp.cancel(p*q*r/y**6), x, y)
    assert minimal.total_degree() == 12
    factors = [(sp.Poly(x, x, y), 2), (sp.Poly(x**4+y**4, x, y), 1),
               (sp.Poly(6441881*x**6-1555528*y**6, x, y), 1)]
    product = sp.Poly(1, x, y)
    for factor, exponent in factors:
        assert factor.is_sqf and factor.gcd(product).total_degree() == 0
        product *= factor**exponent
    assert minimal.monic() == product.monic() and minimal.gcd(sp.Poly(x**6+y**6, x, y)).total_degree() == 0
    assert algebra.weight(algebra.add(algebra.source, (1,)*6)) == (1, 0, 0)
    assert (1+2+0-1) % 3 == 2
    print('Transverse cubic Jacobian functional on the source at x=y=1:', sp.Rational(631, 3), flush=True)
    return np.array(point, dtype=np.int64).ravel()


def mod101(matrix):
    return np.array(matrix.applyfunc(lambda v: int(v.p)*pow(int(v.q), -1, 101) % 101).tolist(), dtype=np.int64)


def macaulay(forms, degree, binary, path):
    n = forms.shape[1]
    a, b = np.triu_indices(n)
    pairs = list(zip(a, b))
    rows = forms[:, a, b]*(1+(a != b)) % 101
    terms = list(combinations_with_replacement(range(n), degree))
    position = {m: i for i, m in enumerate(terms)}
    def multiples():
        for h in combinations_with_replacement(range(n), degree-2):
            indices = np.array([position[tuple(sorted((*h, *pair)))] for pair in pairs])
            for row in rows:
                active = np.flatnonzero(row)
                yield indices[active], row[active]
    write_rows(path, len(terms), multiples())
    rank = int(subprocess.check_output([binary, path], text=True))
    return rank, len(terms)


def main():
    changes, denominators = base_family()
    fixed_surface(denominators)
    triple = multiplicity_chart(denominators, 3, 3)
    assert triple.shape == (28, 19)
    sample = local_cubic(denominators, triple)
    matrix, _, _ = quadratic_columns()
    reduced, pivots = algebra.echelon(matrix)
    assert len(pivots) == 21
    forms = np.zeros((21, 60, 60), dtype=np.int64)
    a, b = np.triu_indices(60)
    forms[:, a, b] = forms[:, b, a] = reduced[:21]*np.where(a == b, 1, 51) % 101
    def restrict(chart):
        m = mod101(changes*chart)
        assert len(algebra.echelon(m)[1]) == m.shape[1]
        return m.T@forms@m % 101
    q = restrict(triple)
    values = sample@q@sample % 101
    assert np.any(values)
    print('Nonzero global Jacobian obstructions at the local example:', np.count_nonzero(values), flush=True)
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        for i, order, degree, expected in ((3, 5, 3, 35), (1, 4, 4, 715), (3, 4, 5, 6188)):
            subspace = multiplicity_chart(denominators, i, order)
            rank, width = macaulay(restrict(subspace), degree, binary, path/'rows')
            assert rank == width == expected
            print('Coordinate', VARIABLES[i], 'order', order, 'full homogeneous rank', rank, flush=True)
        plane = np.zeros((19, 14), dtype=np.int64)
        plane[:, 0] = sample
        plane[1:, 1:] = np.random.default_rng(593).integers(-2, 3, (18, 13))
        assert len(algebra.echelon(plane)[1]) == 14
        rank, width = macaulay(plane.T@q@plane % 101, 5, binary, path/'rows')
        assert rank == width == 8568
        print('Projective 13-plane in the triple family, full quintic rank:', rank, flush=True)


if __name__ == '__main__':
    main()
