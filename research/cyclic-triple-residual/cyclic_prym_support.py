"""Checks for cyclic-prym-support.md, with the protected coefficients.

Use Python 3, NumPy, SymPy and PyYAML. Run without -O. All sets of
parameters tested by the array criterion are projective coefficient
spaces, not samples. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import numpy as np
import sympy as sy

from cyclic_quartic_support import kernel
from small_denominator_bound import (add, add_weight, axes, basis_matrix, echelon,
                                     gradient, monomials, shifted, source, units, weight)


r, c, d, p, s = sy.symbols("r c d p s")
k = sy.Rational(5, 7)
ell = k*(r**3 + r*d + c*d)
m = r**6 + k*(r**3*c*d + r**2*c*d + r*d**3)
n = c**6 + d**6
b = m-ell**2/4
a = sy.Rational(1, 27)


def zero(f):
    assert sy.cancel(f) == 0


def mod101(v):
    num, den = sy.fraction(v)
    return int(num)*pow(int(den), -1, 101) % 101


def disc(x, t):
    return x**2-4*x**3-4*t+18*t*x-27*t**2


def crossings():
    C, z, u, v, L = sy.symbols('C z u v L')
    D = disc(p, n)
    for q, expected in [(m, 1), (b, 97)]:
        poly = sy.Poly(D.subs(p, q), r)
        assert poly.degree() == 18 and poly.LC().is_Rational
        x = sy.Poly(poly.as_expr().subs({c: 1, d: 1}), r)
        assert mod101(x.discriminant()) == expected
    zero(27*disc(p, a)+(3*p-1)**2*(12*p+5))
    # The p-leading coefficient of the reverse algebra at C=1.
    H = (p**2-3*v)*s**2+(p-9*v)*s+1-3*p
    B = 1+s+p*s**2+v*s**3
    P = 4*z**2*(p-u+L**2/4)*H**3-27*(u-p)*disc(p, v)*B**3
    assert sy.degree(P, p) == 7
    zero(P.expand().coeff(p, 7)-4*s**6*(z**2-27))
    # The common first jet for a combination with a quadratic T^3 coefficient.
    U, V, W = 9*v-C*p, 2*(C**2-3*p), 2*(p**2-3*C*v)
    lam = L**2/4
    logg = 1/(p-u+lam)+2/(p-u)
    zero(3*W+2*C*U+p*V)
    zero((-2/L)*((3*W+2*C*U+u*V)*logg/6+V/2)+L*V/(12*(p-u+lam)))
    print("Graph discriminants 1 and 97 modulo 101, reverse leading term and joint jet OK")


def cubics():
    u, v, _, x, y, w = axes
    labels = [e for e in monomials(6) if max(e) <= 4 and weight(e) == weight(source)]
    assert len(labels) == 41
    for is_linear, forms in [
            (False, (u**3+u*y*w+v*x*y,)),
            (True, (w**3, u*v*w, x*v**2, y*v**2))]:
        polys = [sy.Poly(f, *axes).as_dict() for f in forms]
        target = (0, 0, int(not is_linear))
        assert all(add_weight(weight(t), weight(source)) == target
                   for poly in polys for t in poly)
        jac = [shifted(gradient[i], h) for i in range(6) for h in monomials(4)
               if weight(h) == add_weight(weight(units[i]), target)]
        cols = [shifted(poly, e) for poly in polys for e in labels]
        mat = basis_matrix(jac+cols)
        split = len(jac)
        assert len(echelon(mat[:, :split], prime=101)[1]) == split
        if not is_linear:
            assert split == 77 and len(echelon(mat, prime=101)[1]) == mat.shape[1]
            print("Cubic for ell, independent Jacobian and source columns", split, len(labels))
            continue
        maps = kernel(mat[:, :split].T) @ mat[:, split:] % 101
        assert split == 76 and maps.shape[1] == 4*41
        sizes = arrays(maps)
        assert sizes == [75, 71, 40, 11, 6, 3, 0]
        print("All affine linear poles, array dimensions through degree seven", sizes)


def arrays(maps):
    """Rows are solutions, with one 41-vector for each exponent in keys."""
    basis = units[:4]
    keys = [v[:4] for v in basis]
    sol = kernel(maps).reshape(-1, 4, 41)
    sizes = [len(sol)]
    for degree in range(2, 8):
        width = 4*len(sol)
        blocks, equations = {}, []
        for j, e in enumerate(basis):
            for i, v in enumerate(keys):
                dst = add(v, e[:4])
                part = np.zeros((41, 4, len(sol)), dtype=np.int64)
                part[:, j, :] = sol[:, i, :].T
                part = part.reshape(41, width)
                if dst in blocks:
                    equations.append(part-blocks[dst])
                else:
                    blocks[dst] = part
        coeff = kernel(np.vstack(equations))
        sizes.append(len(coeff))
        if not len(coeff):
            break
        keys = list(monomials(degree, 4))
        assert set(keys) == set(blocks)
        sol = np.stack([coeff @ blocks[v].T % 101 for v in keys], axis=1)
        # Check every original equation with the reconstructed indices.
        idx = {v: i for i, v in enumerate(keys)}
        for mu in monomials(degree-1, 4):
            local = np.hstack([sol[:, idx[add(mu, e[:4])], :] for e in basis])
            assert not np.any(local @ maps.T % 101)
    return sizes


def critical_values():
    """Norm of the r-discriminant on c^6+d^6=a, and the omitted-variable faces."""
    G = n-a
    vals = []
    for t in [sy.Rational(1, 3), sy.Rational(-5, 12)]:
        assert disc(t, a) == 0
        # For the face without r, b = -k^2 c^2 d^2/4.
        assert t**3 != (-k**2/4)**3*(a/2)**2 and t
        for q, degree in [(m, 114), (b, 120)]:
            pol = sy.Poly(q-t, r)
            assert pol.degree() == 6 and pol.LC().is_Rational
            R = sy.Poly(sy.resultant(G, pol.discriminant(), c), d)
            mod = sy.Poly.from_dict({i: mod101(x) for i, x in R.terms()}, d, modulus=101)
            assert R.degree() == mod.degree() == degree
            assert sy.gcd(mod, mod.diff()).degree() == 0
            assert mod.eval(0)
            # No finite critical r on the faces c=0 and d=0.
            g = pol.discriminant()
            for x, y in [(c, d), (d, c)]:
                assert sy.gcd(sy.Poly(g.subs(x, 0), y), sy.Poly(y**6-a, y)).degree() == 0
            vals.append((degree, int(mod.eval(0)) % 101))
    assert vals == [(114, 100), (120, 6), (114, 14), (120, 17)]
    print("Squarefree critical norms (degree, constant mod 101)", vals)


def infinity():
    """Find all exposed faces for equal negative c,d weights."""
    U, T, w = sy.symbols("U T w")
    # After c=lambda*d only the exponent on d matters here.
    F = (T**6 + ell*s*T**3 + 1+s+m*s**2+a*s**3)
    f = sy.cancel(F.subs({c: d, s: w**6, r: U/w**2}))
    points = [(0, 0, 0, 0), (0, 0, 6, 0), (0, 0, 18, 0),
              (6, 0, 0, 0), (0, 6, 0, 0), (3, 3, 0, 0),
              (1, 3, 4, 1), (0, 3, 6, 2), (3, 0, 6, 2),
              (2, 0, 8, 2), (1, 0, 10, 3)]
    assert set(sy.Poly(f, U, T, w, d).monoms()) == set(points)
    assert len(sy.Poly(sy.cancel(F.subs({s: w**6, r: U/w**2})), U, T, w, c, d).terms()) == 11
    pts = sy.Matrix(points)
    facets = {}
    for ids in combinations(range(len(points)), 4):
        M = sy.Matrix.vstack(*(pts[i, :]-pts[ids[0], :] for i in ids[1:]))
        kernel_vectors = M.nullspace()
        if len(kernel_vectors) != 1:
            continue
        for direction in (kernel_vectors[0], -kernel_vectors[0]):
            values = list(pts*direction)
            if min(values) == values[ids[0]]:
                I = frozenset(i for i, t in enumerate(values) if t == min(values))
                facets[I] = sy.sign(direction[3])
    assert len(facets) == 8
    faces = {I for I, sign in facets.items() if sign < 0}
    assert len(faces) == 5
    for f in facets:
        faces.update([I & f for I in faces if len(I & f) >= 2])
    assert len(faces) == 38
    depends = set()
    for I in faces:
        mat = sy.Matrix([[1, *points[i]] for i in I])
        if mat.rank() < len(I):
            depends.add(tuple(sorted(I)))
    assert depends == {
        (0, 1, 2), (0, 1, 2, 7), (0, 1, 2, 10), (0, 1, 2, 7, 10),
        (3, 4, 5), (0, 3, 4, 5), (2, 3, 4, 5),
        (3, 4, 5, 7, 8), (0, 3, 4, 5, 7, 8), (2, 3, 4, 5, 7, 8)}
    assert k**2 != 4 and 4+27*a
    print("Infinity faces with at least two terms", len(faces), "affinely dependent", len(depends))


if __name__ == '__main__':
    crossings()
    cubics()
    infinity()
    critical_values()
