"""Impose both ordinary identities on the same pair of double-cover numerator fields."""
from math import gcd, lcm

import sympy as sp

from nonic_base_denominators import base_family
from nonic_base_fields import expression
from nonic_factored_fields import euler_divergence
from nonic_field_elimination import contradiction, primitive
from nonic_global_test import A, BASE, F, VARIABLES, base_poly, cover, equations, field_basis, remainder
from nonic_ordinary import block
from nonic_sparse_corrections import CHARACTER, algebra, axes, explicit_lift, monomial_fields


def first_equation_chart(divisor):
    chart, denominators = base_family()
    sextic, c, beta = cover(F)
    basis = [(k, i, m.monoms()[0]) for k, i, m in field_basis(CHARACTER)]
    basis.sort(key=lambda e: -e[0])
    b_coordinates = [(i, m) for k, i, m in basis if k]
    width = len(b_coordinates)
    def row(field):
        slope = sp.cancel(expression(field[2])/axes[2])
        parts = [remainder(expression(field[i])-axes[i]*slope, sextic) for i in BASE]
        tables = [[x.as_dict() for x in pair] for pair in parts]
        return [tables[i][k].get(m, 0) for k, i, m in basis]

    _, origin = explicit_lift()
    corrections = monomial_fields(4, CHARACTER, remove_euler=True)
    lifts = [origin]+[[{algebra.add(algebra.source, m): 7} if i == j else {} for j in range(6)]
                      for i, m in corrections]
    particular = chart.T*sp.Matrix([row(field) for field in lifts])
    _, _, koszul, _ = block(CHARACTER, algebra.polynomial)
    reduced, pivots = sp.Matrix([row(field) for field in koszul]).rref()
    assert len(pivots) == 231 and sum(i < width for i in pivots) == 174
    reduced = reduced[:231, :]
    particular -= particular[:, list(pivots)]*reduced
    assert particular[1:, :width].is_zero_matrix
    fields = sp.Matrix.vstack(particular[0, :], reduced[:174, :])
    syzygies = fields[:, :width]*(9*sp.eye(width)-euler_divergence(b_coordinates))
    forbidden = [j for j, (_, m) in enumerate(b_coordinates) if any(v < w for v, w in zip(m, divisor))]
    kernel = syzygies[:, forbidden].T.nullspace() if forbidden else [sp.eye(fields.rows)[:, j] for j in range(fields.rows)]
    anchor = next(j for j, v in enumerate(kernel) if v[0])
    origin = kernel[anchor]/kernel[anchor][0]
    embedding = sp.Matrix.hstack(origin, *(v-v[0]*origin for j, v in enumerate(kernel) if j != anchor))
    selected = embedding.T*fields
    vectors = sp.Matrix.vstack(selected[0, :], particular[1:, :], selected[1:, :], reduced[174:, :])
    integral = []
    for j in range(vectors.rows):
        d = denominators[j].as_dict() if j < len(denominators) else {}
        v = vectors.row(j).todok()
        scale = lcm(*(int(sp.denom(x)) for x in [*d.values(), *v.values()]))
        d = {m: int(scale*x) for m, x in d.items()}
        v = {i: int(scale*x) for (_, i), x in v.items()}
        content = gcd(*d.values(), *v.values())
        d = {m: x//content for m, x in d.items()}
        a, b = [{} for _ in range(5)], [{} for _ in range(5)]
        for col, x in v.items():
            k, i, m = basis[col]
            (b if k else a)[i][m] = x//content
        integral.append((d, a, b))
    return integral, len(denominators), selected.rows, c, beta


def add_term(out, key, value):
    if value:
        out[key] = out.get(key, 0)+value


def along(field, polynomial):
    out = {}
    for i, component in enumerate(field):
        for m, x in component.items():
            for s, y in polynomial.items():
                if s[i]:
                    t = list(map(sum, zip(m, s)))
                    t[i] -= 1
                    add_term(out, tuple(t), x*y*s[i])
    return {k: v for k, v in out.items() if v}


def multiply(f, g):
    out = {}
    for m, x in f.items():
        for t, y in g.items():
            add_term(out, tuple(map(sum, zip(m, t))), x*y)
    return out


def subtract(f, g):
    out = f.copy()
    for k, x in g.items():
        add_term(out, k, -x)
    return {k: v for k, v in out.items() if v}


def divergence(field):
    out = {}
    for i, component in enumerate(field):
        for m, x in component.items():
            if m[i]:
                t = list(m)
                t[i] -= 1
                add_term(out, tuple(t), m[i]*x)
    return {k: v for k, v in out.items() if v}


def coefficient_system(divisor):
    family, den_count, field_count, c, beta = first_equation_chart(divisor)
    c, beta, source = c.as_dict(), beta.as_dict(), base_poly(A).as_dict()
    third, fourth = {}, {}
    for j, (dj, a, b) in enumerate(family):
        g = along(b, beta)
        assert subtract(subtract(along(a, c), multiply(c, g)), multiply(source, dj)) == {}
        second = subtract(multiply(beta, g), along(b, c))
        assert along(a, beta) == second
        div_a = subtract(divergence(a), g)
        div_b = divergence(b)
        syzygy = [dict((m, 9*v) for m, v in entry.items()) for entry in b]
        for i in range(5):
            for m, v in div_b.items():
                t = list(m)
                t[i] += 1
                add_term(syzygy[i], tuple(t), -v)
        divided = []
        for entry in syzygy:
            part = {}
            for m, v in entry.items():
                if v:
                    t = tuple(x-y for x, y in zip(m, divisor))
                    assert min(t) >= 0
                    part[t] = v
            divided.append(part)
        for i in range(den_count):
            d = family[i][0]
            key = (min(i, j), max(i, j))
            for m, v in subtract(multiply(d, div_a), along(a, d)).items():
                add_term(third.setdefault(m, {}), key, v)
            for m, v in along(divided, d).items():
                add_term(fourth.setdefault(m, {}), key, v)
    independent_evaluation(family, divisor, third, fourth, beta, c)
    polynomial_rows = []
    for side in (third, fourth):
        polynomial_rows.append([r for row in side.values() if (r := primitive({k: int(v) for k, v in row.items()}))])
    return polynomial_rows[0], polynomial_rows[1], len(family)-1, den_count, field_count


def independent_evaluation(family, divisor, third, fourth, beta, c):
    """Check the sparse coefficient arrays against the polynomial-ring implementation."""
    values = [1]+[j % 7 - 3 for j in range(1, len(family))]
    def polynomial(data):
        return sp.Poly.from_dict(data, VARIABLES, domain=sp.QQ)
    def combination(pieces):
        out = {}
        for z, terms in zip(values, pieces, strict=True):
            for m, v in terms.items():
                add_term(out, m, z*v)
        return polynomial(out)
    d = combination([d for d, a, b in family])
    a = [combination([a[i] for _, a, _ in family]) for i in range(5)]
    b = [combination([b[i] for _, _, b in family]) for i in range(5)]
    first, second, third_direct, fourth_direct = equations(d, base_poly(0), polynomial(c), polynomial(beta), a, b)
    assert first == base_poly(A)*d and second.is_zero
    def evaluate(system):
        return polynomial({m: sum(v*values[i]*values[j] for (i, j), v in eq.items()) for m, eq in system.items()})
    assert evaluate(third) == third_direct
    assert polynomial({divisor: 1})*evaluate(fourth) == -9*fourth_direct


def main():
    # Prefix lengths of successively selected sparse rational coefficient equations.
    proofs = {
        (1, 0, 2, 0, 0): ((1190, 284, 107, 24), (64, 125, 270, 160, 24, 64, 90, 90, 90, 12, 12, 12)),
        (0, 0, 2, 0, 0): ((1191, 387, 126, 43), (40, 12, 12, 24, 125, 64, 12, 210, 340, 1531)),
        (1, 0, 1, 0, 0): ((1191, 383, 132, 49), (160, 64, 12, 40, 12, 40, 90, 40, 270, 1549)),
    }
    for divisor, (expected, schedule) in proofs.items():
        third, fourth, n, den_count, field_count = coefficient_system(divisor)
        assert (len(third), len(fourth), n, field_count) == expected and den_count == 28
        assert contradiction(third+fourth, n, schedule)
        print('Common numerator contradiction:', divisor, 'with', n, 'affine parameters', flush=True)


if __name__ == '__main__':
    main()
