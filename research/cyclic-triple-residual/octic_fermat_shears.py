"""Verify the octic shear solutions at five and their obstruction modulo 25."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

import sympy as sp

from low_degree_corrections import monomial_fields
from octic_equations import accumulate, cross
from octic_source_lift import F, axes
from small_denominator_bound import add, monomials, source, sub, units, weight

FIFTHS = [tuple(5*x for x in e) for e in units]
SIXTHS = [tuple(6*x for x in e) for e in units]
INVARIANT = (0, 0, 0)


def field(entries):
    return [entries.get(j, {}) for j in range(6)]


def first_identity_corrections():
    """A spanning set for n(Fermat) = A d in the required weight."""
    for m in monomials(8):
        if weight(m) != INVARIANT:
            continue
        target = add(source, m)
        j = next((j for j, degree in enumerate(target) if degree >= 5), None)
        if j is not None:
            yield {m: 1}, field({j: {sub(target, FIFTHS[j]): 1}})
    for j, k in combinations(range(6), 2):
        required = weight(add(source, add(units[j], units[k])))
        for m in monomials(4):
            if weight(m) == required:
                yield {}, field({j: {add(m, FIFTHS[k]): 1}, k: {add(m, FIFTHS[j]): -1}})


@lru_cache(None)
def fermat_remainder(m):
    if m[2] < 6:
        return {m: 1}
    out = {}
    for j in (0, 1, 3, 4, 5):
        accumulate(out, fermat_remainder(add(sub(m, SIXTHS[2]), SIXTHS[j])), -1)
    return out


def remainder(column):
    out = {}
    for m, value in column.items():
        accumulate(out, fermat_remainder(m), value)
    return {m: value % 5 for m, value in out.items() if value % 5}


def lift_system(parameters):
    """Return the rows of M(p) and b(p) for M(p)y = b(p) over F_5."""
    corrections = list(first_identity_corrections())
    matrix = {}
    rhs = {}
    for i, (direction, p) in enumerate(parameters):
        denominator = {add(p, FIFTHS[direction]): 1}
        numerator = field({direction: {add(p, source): 1}})
        for j, (d, n) in enumerate(corrections):
            col = cross(denominator, n)
            accumulate(col, cross(d, numerator), 1)
            for m, value in remainder(col).items():
                matrix.setdefault(m, []).append((j, i, value))
    for i, j in combinations_with_replacement(range(len(parameters)), 2):
        a, m = parameters[i]
        b, n = parameters[j]
        hessian = sp.Poly(F.diff(axes[a], axes[b])/5, *axes, domain=sp.QQ)
        shift = add(source, add(m, n))
        target = {add(shift, k): int(v.p)*pow(int(v.q), -1, 5)*(1 + (i != j))
                  for k, v in hessian.terms()}
        for exponent, value in remainder(target).items():
            rhs.setdefault(exponent, []).append(((i, j), value))
    return [(matrix.get(m, []), rhs.get(m, [])) for m in sorted(matrix.keys() | rhs.keys())]


def project_row(row, pivots):
    while row:
        j = max(row)
        scale = row[j]
        if j not in pivots:
            inv = pow(scale, -1, 5)
            pivots[j] = [(k, v*inv % 5) for k, v in row.items()]
            return
        for k, v in pivots[j]:
            new = (row.get(k, 0) - scale*v) % 5
            if new:
                row[k] = new
            else:
                row.pop(k, None)


def necessary_equations(system, variables, degree):
    """Multiply by degree-d monomials and eliminate every product containing y."""
    n = len(variables)
    linear = {m: j for j, m in enumerate(combinations_with_replacement(range(n), degree + 1))}
    final = list(combinations_with_replacement(range(n), degree + 2))
    final_index = {m: j for j, m in enumerate(final)}
    pivots = {}
    for multiplier in combinations_with_replacement(range(n), degree):
        left = [linear[tuple(sorted((*multiplier, i)))] for i in range(n)]
        right = {pair: -1-final_index[tuple(sorted(multiplier + pair))]
                 for pair in combinations_with_replacement(range(n), 2)}
        for matrix, rhs in system:
            row = {j*len(linear) + left[i]: value for j, i, value in matrix}
            row.update({right[pair]: value for pair, value in rhs})
            project_row(row, pivots)
    return [sum(v*sp.prod(variables[i] for i in final[-j-1]) for j, v in row)
            for k, row in pivots.items() if k < 0]


def chart_basis(polys, variables, chart):
    substitution = {x: 0 for x in variables[:chart]}
    substitution[variables[chart]] = 1
    return sp.groebner([p.xreplace(substitution) for p in polys], *variables, modulus=5, order='grevlex')


def exclude_lifts(parameters):
    variables = sp.symbols('p:' + str(len(parameters)))
    system = lift_system(parameters)
    polys = []
    for degree in range(3):
        polys.extend(necessary_equations(system, variables, degree))
        residual = []
        for j in range(len(variables)):
            basis = chart_basis(polys, variables, j)
            if list(basis) != [1]:
                residual.append((j, basis))
        if not residual:
            return
    # On a surviving chart a coordinate whose power vanishes is zero at every point.
    for j, basis in residual:
        keep = [j] + [k for k in range(j + 1, len(variables))
                       if basis.reduce(variables[k]**16)[1] != 0]
        assert len(keep) < len(parameters)
        exclude_lifts([parameters[k] for k in keep])


def verify_coprime_example(fermat):
    x0, x1, x2, y0, y1, _ = axes
    a = x0**3*y0**3
    denominator = x1**5*x2**3 + y1**5*y0**3
    numerator = [0, a*x2**3, 0, 0, a*y0**3, 0]

    def polynomial(expr):
        return sp.Poly(expr, *axes, modulus=5)

    first = sum(n*fermat.diff(x) for n, x in zip(numerator, axes))
    second = sum(denominator*sp.diff(n, x) - n*denominator.diff(x) for n, x in zip(numerator, axes))
    assert polynomial(first - a*denominator).is_zero and polynomial(second).is_zero
    assert polynomial(denominator).gcd(polynomial(fermat)).is_one
    assert polynomial(denominator).gcd(polynomial(numerator[1])).gcd(polynomial(numerator[4])).is_one


def verify():
    fermat = sum(z**6 for z in axes)
    assert all(c % 5 == 0 for c in sp.Poly(7*(F-fermat), *axes).coeffs())
    verify_coprime_example(fermat)
    fields = monomial_fields(3, INVARIANT)
    families = ((1,), (2,), (4,), (5,), (1, 4), (1, 5), (4, 5), (1, 4, 5))
    for group, expected in zip(families, (8, 4, 8, 6, 5, 4, 3, 4), strict=True):
        assert all(source[i] == 0 for i in group)
        parameters = [(i, m) for i, m in fields if i in group
                      and (len(group) == 1 or all(m[k] == 0 for k in group))]
        assert len(parameters) == expected
        exclude_lifts(parameters)
        print(f'Ordinary first-order lifts excluded for {group}, {len(parameters)} parameters.', flush=True)


if __name__ == '__main__':
    verify()
