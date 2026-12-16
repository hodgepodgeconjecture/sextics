"""Rational parameter charts for the simultaneous degree-nine ordinary equations."""
from fractions import Fraction
from math import lcm

from nonic_classes import sparse_integer_pivots, sparse_integer_rank
from nonic_global_test import A, BASE, F, VARIABLES, base_poly, cover, equations, field_basis
from octic_source_lift import algebra


def first_equation_columns(character, c, beta):
    grad_c = [c.diff(x) for x in VARIABLES]
    grad_beta = [beta.diff(x) for x in VARIABLES]
    scale = lcm(*(int(q.q) for q in c.coeffs() + beta.coeffs()))**2
    for block, i, term in field_basis(character):
        g = term*grad_beta[i]
        if block == 0:
            forms = term*grad_c[i], g
        else:
            forms = -c*g, term*grad_c[i] - beta*g
        yield {(k, m): int(q*scale) for k, f in enumerate(forms) for m, q in f.terms() if q}


def chart(character, c, beta):
    full = list(first_equation_columns(character, c, beta))
    source, = base_poly(A).monoms()
    indivisible = [{key: value for key, value in column.items()
                    if any(i < j for i, j in zip(key[1], source))} for column in full]
    pivots = list(sparse_integer_pivots(indivisible))
    constrained = {j for j, row in pivots}
    free = [j for j in range(len(full)) if j not in constrained]
    return full, pivots, free


def evaluate(character, c, beta, pivots, free, parameters):
    """Evaluate the exact two quadratic residuals at any rational free parameters."""
    values = [Fraction(0)]*(len(pivots) + len(free))
    for j, coefficient in zip(free, parameters, strict=True):
        values[j] = Fraction(coefficient)
    for j, row in reversed(pivots):
        values[j] = -sum((values[k]*v for k, v in row.items() if k != j), Fraction(0))/row[j]
    zero = base_poly(0)
    a, b = [zero]*5, [zero]*5
    for (block, i, term), coefficient in zip(field_basis(character), values, strict=True):
        if coefficient:
            (a, b)[block][i] += term.mul_ground(coefficient)
    first, second, _, _ = equations(zero, zero, c, beta, a, b)
    d, e = first.exquo(base_poly(A)), second.exquo(base_poly(A))
    _, _, residual0, residual1 = equations(d, e, c, beta, a, b)
    return (d, e), (a, b), (residual0, residual1)


def joint_dimensions(character, c, beta):
    full, pivots, free = chart(character, c, beta)
    # The first kernel allows any denominator. The second fixes the denominator to zero.
    numerator_space = len(free)
    fixed_freedom = len(full) - sparse_integer_rank(full)
    output = algebra.add_weight(character, algebra.add_weight(character, algebra.weight(algebra.source)))
    coefficients = sum(1 for degree in (18, 15) for m in algebra.monomials(degree, n=len(BASE))
                       if algebra.weight((*m[:2], 0, *m[2:])) == output)
    # Replay back substitution and polynomial division at a reproducible chart point.
    (d, e), _, residuals = evaluate(character, c, beta, pivots, free, [1]*len(free))
    assert not (d.is_zero and e.is_zero) and any(not p.is_zero for p in residuals)
    return len(full), numerator_space, numerator_space - fixed_freedom, fixed_freedom, coefficients


if __name__ == '__main__':
    _, c, beta = cover(F)
    for h, expected in zip(algebra.weights[:6], [(324, 87, 237), (325, 88, 237),
                                                 (309, 78, 231), (309, 77, 232),
                                                 (308, 78, 230), (310, 77, 233)], strict=True):
        sizes = joint_dimensions(h, c, beta)
        assert sizes[1:4] == expected
        print(h, 'fields, first-equation dimension, denominator dimension, fixed freedom, residual coefficients:',
              *sizes, flush=True)
