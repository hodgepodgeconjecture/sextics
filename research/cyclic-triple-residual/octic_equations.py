"""Export exact quadrics and test rational parameter values in the full octic system."""
import argparse
import json
from itertools import combinations, combinations_with_replacement
from math import gcd
from pathlib import Path

import sympy as sp

from low_degree_corrections import hessian_columns, monomial_fields
from octic_source_lift import algebra, axes, load_lift
from sympy.polys.matrices import DomainMatrix


def residual_rows(columns, nuisance):
    """Eliminate the first columns over Q using primitive integer row operations."""
    by_monomial = {}
    for j, column in enumerate(columns):
        for monomial, value in column.items():
            if value:
                by_monomial.setdefault(monomial, {})[j] = int(value)
    rows = list(by_monomial.values())
    supports = [set() for _ in range(nuisance)]
    for i, row in enumerate(rows):
        for j in row:
            if j < nuisance:
                supports[j].add(i)
    rank = 0
    while True:
        candidates = [(len(s), j) for j, s in enumerate(supports) if s]
        if not candidates:
            break
        _, j = min(candidates)
        i = min(supports[j], key=lambda k: (len(rows[k]), abs(rows[k][j]).bit_length(), k))
        pivot = rows[i]
        rows[i] = {}
        for k in pivot:
            if k < nuisance:
                supports[k].remove(i)
        for a in list(supports[j]):
            old = rows[a]
            divisor = gcd(pivot[j], old[j])
            left, right = pivot[j] // divisor, old[j] // divisor
            row = {k: v * left for k, v in old.items()}
            for k, v in pivot.items():
                value = row.get(k, 0) - right * v
                if value:
                    row[k] = value
                    if k < nuisance and k not in old:
                        supports[k].add(a)
                else:
                    row.pop(k, None)
                    if k < nuisance and k in old:
                        supports[k].remove(a)
            if row:
                content = gcd(*row.values())
                if content > 1:
                    row = {k: v // content for k, v in row.items()}
            rows[a] = row
        rank += 1
    return [[r.get(j, 0) for j in range(nuisance, len(columns))] for r in rows if r], rank


def coefficients(f):
    return {m: int(c) for m, c in sp.Poly(f, *axes, domain=sp.ZZ).terms() if c}


def accumulate(out, term, scale=1):
    for m, v in term.items():
        out[m] = out.get(m, 0) + v * scale


def cross(D, N):
    """Compute D div(N) - N(D) on sparse integer polynomials."""
    column = {}
    for i, entry in enumerate(N):
        if not entry:
            continue
        unit = algebra.units[i]
        for m, v in D.items():
            for n, u in entry.items():
                factor = n[i] - m[i]
                if factor:
                    exp = algebra.sub(algebra.add(m, n), unit)
                    column[exp] = column.get(exp, 0) + factor * v * u
    return {m: v for m, v in column.items() if v}


def jacobian_blocks(fields, D, B):
    # The entire expression is scaled by 35 to clear all denominators.
    dc = coefficients(D)
    linear = []
    for i, m in fields:
        shift = algebra.add(algebra.source, m)
        column = algebra.shifted(algebra.derivative(dc, i), shift, -70)
        if m[i]:
            accumulate(column, algebra.shifted(dc, algebra.sub(shift, algebra.units[i]), 35 * m[i]))
        linear.append(column)
    J = algebra.jacobian_columns(16, algebra.weight(algebra.source))
    return J, [coefficients(35 * B), *linear, *hessian_columns(fields, -5)]


def jacobian_equations(fields, D, B):
    J, quadrics = jacobian_blocks(fields, D, B)
    rows, rank = residual_rows(J + quadrics, len(J))
    assert (len(rows), rank) == (59, 1424)
    return rows


def ordinary_blocks(fields, D, N):
    # Uniformly scale every denominator and numerator by 35 so that the
    # parameters agree with D = t D_* + sum v_i V_i(F).
    denominators = [coefficients(35 * D)]
    numerators = [[coefficients(35 * n) for n in N]]
    for i, m in fields:
        denominators.append(algebra.shifted(algebra.gradient[i], m, 5))
        numerators.append([{algebra.add(algebra.source, m): 35} if k == i else {} for k in range(6)])
    koszul, multiples = ordinary_freedom()
    return denominators, numerators, koszul, multiples


def ordinary_freedom():
    koszul = []
    for i, j in combinations(range(6), 2):
        weight = algebra.weight(algebra.add(algebra.source, algebra.add(algebra.units[i], algebra.units[j])))
        for m in algebra.monomials(4):
            if algebra.weight(m) == weight:
                field = [{} for _ in axes]
                field[i] = algebra.shifted(algebra.gradient[j], m)
                field[j] = algebra.shifted(algebra.gradient[i], m, -1)
                koszul.append(field)
    multiples = [algebra.shifted(algebra.polynomial, m) for m in algebra.monomials(10)
                 if algebra.weight(m) == algebra.weight(algebra.source)]
    return koszul, multiples


def ordinary_columns(blocks):
    denominators, numerators, koszul, multiples = blocks
    nuisance = multiples + [cross(d, k) for d in denominators for k in koszul]
    quadrics = []
    for i, j in combinations_with_replacement(range(len(denominators)), 2):
        q = cross(denominators[i], numerators[j])
        if i != j:
            accumulate(q, cross(denominators[j], numerators[i]))
        quadrics.append(q)
    return nuisance, quadrics


def ordinary_equations(blocks):
    nuisance, quadrics = ordinary_columns(blocks)
    return residual_rows(nuisance + quadrics, len(nuisance))


def test_candidate(parameters, blocks):
    rationals = [sp.Rational(v) for v in parameters]
    common = sp.ilcm(*[v.q for v in rationals])
    D = {}
    N = [{} for _ in axes]
    denominators, numerators, koszul, multiples = blocks
    for v, d, n in zip(rationals, denominators, numerators, strict=True):
        factor = int(common * v)
        accumulate(D, d, factor)
        for out, term in zip(N, n):
            accumulate(out, term, factor)
    D = {m: v for m, v in D.items() if v}
    assert D
    nuisance = multiples + [cross(D, k) for k in koszul]
    rows, rank = residual_rows(nuisance + [cross(D, N)], len(nuisance))
    print('Ordinary numerator exists:', not rows, 'linear and augmented ranks:', rank, rank + bool(rows))
    return not rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write the parameter labels, monomial order and integer equations as JSON.')
    parser.add_argument('--ordinary', action='store_true', help='Include the additional necessary equations from the ordinary system.')
    parser.add_argument('--test', type=Path, help='Test 35 rational adjustments in JSON array order with t=1 in the full ordinary system.')
    args = parser.parse_args()
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    D, N, B = load_lift()
    if args.test:
        values = json.loads(args.test.read_text())
        if len(values) != len(fields):
            parser.error('Expected 35 rational adjustments.')
        test_candidate([1, *values], ordinary_blocks(fields, D, N))
        return
    rows = jacobian_equations(fields, D, B)
    source = 'Jacobian quotient'
    if args.ordinary:
        rows, rank = ordinary_equations(ordinary_blocks(fields, D, N))
        assert rank == 1420
        print('Ordinary nuisance rank:', rank)
        source = 'ordinary equations with numerator products treated independently'
    # A good prime for this integer row basis. Exact elimination need not
    # produce a saturated lattice at every prime.
    dimension = DomainMatrix.from_list([[v % 107 for v in row] for row in rows], sp.GF(107)).rank()
    assert dimension == len(rows) == (62 if args.ordinary else 59)
    print(source, 'independent rational quadrics:', dimension)
    if args.output:
        args.output.write_text(json.dumps({
            'source': source, 'parameter_order': ['t', *fields],
            'quadratic_monomial_indices': list(combinations_with_replacement(range(36), 2)),
            'integer_equations': rows,
        }) + '\n')


if __name__ == '__main__':
    main()
