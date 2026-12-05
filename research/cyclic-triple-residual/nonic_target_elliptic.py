"""Compute the first target-character forms on the exceptional surface over the (X0,Y0) line."""
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from nonic_base_denominators import A, F, VARIABLES, algebra, base_family, base_poly, quadratic_columns
from nonic_common_field import first_equation_chart
from nonic_global_test import W
from nonic_transverse_cubic import macaulay, mod101


def cubic_family(denominators):
    normal = (1, 3, 4)
    terms = sorted(set().union(*(d.monoms() for d in denominators)))
    low = [m for m in terms if sum(m[i] for i in normal) < 3]
    constraints = sp.Matrix([[d.coeff_monomial(m) for d in denominators] for m in low])
    kernel = constraints.nullspace()
    anchor = next(j for j, v in enumerate(kernel) if v[0])
    origin = kernel[anchor]/kernel[anchor][0]
    chart = sp.Matrix.hstack(origin, *(v-v[0]*origin for j, v in enumerate(kernel) if j != anchor))
    assert chart.shape == (28, 19)
    return chart


def exceptional_surface(denominators, chart):
    X, x, y, a, z = VARIABLES
    point = sp.Matrix([1]+[1+j % 3 for j in range(1, chart.cols-1)]+[0])
    d = sum((v*f for v, f in zip(chart*point, denominators)), base_poly(0))
    tangent = 0
    for m, c in d.terms():
        order = m[1]+m[3]+m[4]
        assert order >= 3
        if order == 3:
            tangent += c*sp.prod(b**n for b, n in zip(VARIABLES, m))
    curve = F.subs({x: 0, a: 0, z: 0})
    assert curve == W**6 + sp.Rational(5, 7)*X**3*W**3 + X**6+y**6
    assert sp.Poly(tangent, x).degree() == 2 and tangent.subs({x: 1, a: 0, z: 0}) == 0
    coefficients = sp.Poly(tangent, x)
    linear, quadratic, cubic = [coefficients.nth(j) for j in (2, 1, 0)]
    assert linear != 0
    quartic = sp.Poly(quadratic**2-4*linear*cubic, a, z)
    p, q, r, s, t = [quartic.coeff_monomial(a**j*z**(4-j)) for j in (4, 3, 2, 1, 0)]
    I = sp.Poly(12*p*t-3*q*s+r**2, X, y)
    J = sp.Poly(72*p*r*t+9*q*r*s-27*p*s**2-27*q**2*t-2*r**3, X, y)
    assert (I.total_degree(), J.total_degree()) == (24, 36)
    assert I.gcd(J).as_expr() == X**2*y**4 and not (4*I**3-J**2).is_zero
    assert [(min(m[k] for m in I.monoms()), min(m[k] for m in J.monoms())) for k in (0, 1)] == [(2, 6), (4, 6)]
    residual = sp.Poly(curve, W)
    for var in (X, y):
        assert sp.discriminant(residual.as_expr(), W).subs(var, 0) != 0
    # A degree-nine adjunction numerator must vanish once on y=0 for regularity.
    # The two volume forms together have the ambient determinant character.
    target = algebra.weight(algebra.add(algebra.source, (1,)*6))
    found = []
    for i, j, k in algebra.monomials(9, n=3):
        if k == 0:
            continue
        numerator = (i, 0, j, k, 0, 0)
        weight = algebra.weight(algebra.sub(algebra.add(numerator, (1,)*6), algebra.units[0]))
        if weight == target:
            found.append(X**i*W**j*y**k)
    assert set(found) == {A*X*y**2, X*W**3*y**5}
    assert all(sp.Poly(f, W).degree() < 6 for f in found)
    assert comb(10, 2)-comb(4, 2) == 39
    print('Geometric genus 39; protected-character numerators:', found, flush=True)
    return np.array(point, dtype=np.int64).ravel()


def necessary_normal_jets(denominators, chart):
    """Test the restrictions on logarithmic fields along a varying smooth plane cubic."""
    family, _, _, _, _ = first_equation_chart((0,)*5)
    normals, base = (1, 3, 4), (0, 2)
    rows = {}
    for j, (d, a, b) in enumerate(family):
        for m, v in d.items():
            if sum(m[k] for k in normals) < 3:
                rows.setdefault(('denominator', m), {})[j] = v
        for side, field in enumerate((a, b)):
            for i, component in enumerate(field):
                for m, v in component.items():
                    order = sum(m[k] for k in normals)
                    if order == 0:
                        rows.setdefault(('value', side, i, m), {})[j] = v
                    if order != 1 or i not in normals:
                        continue
                    k = next(k for k in normals if m[k])
                    base_term = tuple(m[k] for k in base)
                    if i != k:
                        rows.setdefault(('off diagonal', side, i, k, base_term), {})[j] = v
                    else:
                        for axis in normals[1:]:
                            sign = int(i == axis)-int(i == normals[0])
                            if sign:
                                row = rows.setdefault(('diagonal', side, axis, base_term), {})
                                row[j] = row.get(j, 0)+sign*v
    matrix = sp.Matrix([[r.get(j, 0) for j in range(len(family))] for r in rows.values()])
    kernel = sp.Matrix.hstack(*matrix.nullspace())
    assert kernel.cols == 218
    scales = []
    for j, d in enumerate(denominators):
        monomial, value = next(iter(family[j][0].items()))
        scales.append(sp.Rational(value, d.coeff_monomial(monomial)))
    projection = sp.diag(*scales)*kernel[:len(scales), :]
    assert projection.rank() == 18
    annihilator = sp.Matrix.hstack(*projection.T.nullspace()).T
    remaining, pivots = (annihilator*chart).rref()
    assert pivots == (18,) and list(remaining[0, :]) == [0]*18+[1]
    anchor = next(j for j in range(kernel.cols) if kernel[0, j])
    origin = kernel[:, anchor]/kernel[0, anchor]
    anchored = sp.Matrix.hstack(origin, *(kernel[:, j]-kernel[0, j]*origin
                                          for j in range(kernel.cols) if j != anchor))
    print('Necessary normal jets give the hyperplane v18=0 for varying smooth cubics.', flush=True)
    return anchored


def main():
    changes, ds = base_family()
    chart = cubic_family(ds)
    necessary_normal_jets(ds, chart)
    point = exceptional_surface(ds, chart)
    matrix, _, _ = quadratic_columns()
    rows, pivots = algebra.echelon(matrix)
    assert len(pivots) == 21
    a, b = np.triu_indices(60)
    forms = np.zeros((21, 60, 60), dtype=np.int64)
    forms[:, a, b] = forms[:, b, a] = rows[:21]*np.where(a == b, 1, 51) % 101
    family = mod101(changes*chart)
    q = family.T@forms@family % 101
    values = point@q@point % 101
    assert np.any(values)
    print('Global Jacobian values at the explicit example modulo 101:', values.tolist(), flush=True)
    plane = np.zeros((19, 14), dtype=np.int64)
    plane[:, 0] = point
    plane[1:-1, 1:] = np.random.default_rng(593).integers(-2, 3, (17, 13))
    assert len(algebra.echelon(family@plane % 101)[1]) == 14
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        rank, width = macaulay(plane.T@q@plane % 101, 5, binary, path/'rows')
        assert rank == width == 8568
        print('Dimension bounds are four on the triple family and three on its jet hyperplane:', rank, flush=True)


if __name__ == '__main__':
    main()
