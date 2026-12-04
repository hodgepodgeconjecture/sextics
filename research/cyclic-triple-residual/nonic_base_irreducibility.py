"""Exclude proper symmetry eigenfactors for every base denominator of the distinguished class."""
from collections import defaultdict

import sympy as sp

from nonic_base_denominators import CHARACTER, base_family
from nonic_factored_fields import integer_equation
from nonic_field_elimination import affine_embedding, linear_consequences, select_rows, simplest, substitute
from nonic_global_test import VARIABLES
from nonic_sparse_corrections import algebra


ANCHOR = (5, 0, 0, 0, 4)


def weight_blocks(degree):
    result = defaultdict(list)
    for m in algebra.monomials(degree, n=5):
        result[algebra.weight((*m[:2], 0, *m[2:]))].append(m)
    return result


def denominator_quotient(denominators):
    terms = weight_blocks(9)[CHARACTER]
    matrix = sp.Matrix([[d.coeff_monomial(m) for m in terms] for d in denominators])
    directions, pivots = matrix[1:, :].rref()
    free = [j for j in range(len(terms)) if j not in pivots]
    identity = sp.eye(len(terms))
    projection = identity[:, free] - identity[:, list(pivots)]*directions[:, free]
    assert len(pivots) == 27 and (matrix[1:, :]*projection).is_zero_matrix
    return matrix[0, :]*projection, {m: projection.row(i) for i, m in enumerate(terms)}


def factor_equations(left, right, fixed, target, quotient):
    equations = [{(0, 0): -v} if v else {} for v in target]
    for i, s in enumerate(left):
        for j, t in enumerate(right):
            key = (i, len(left)-1+j) if j else (0, i)
            for k, v in enumerate(quotient[tuple(map(sum, zip(s, t)))]):
                if v:
                    equations[k][key] = equations[k].get(key, 0) + v*(1 if j else fixed)
    return [eq for row in equations if (eq := integer_equation(row))]


def empty_branches(equations, n):
    """Count terminal rational contradictions, covering both factors at every branch."""
    while (selected := select_rows(equations)):
        linear, pivots, _ = linear_consequences(selected, n)
        if n in pivots:
            assert list(linear.row(-1)) == [0]*n+[1]
            return 1
        embedding, n = affine_embedding(linear, pivots, n)
        equations = substitute(equations, embedding)
    for row in simplest(equations):
        common = set.intersection(*(set(term) for term in row)) - {0}
        if common:
            x = min(common)
            other = {b if a == x else a: v for (a, b), v in row.items()}
            assert {tuple(sorted((x, j))): v for j, v in other.items()} == row
            leaves = 0
            for factor in ({x: 1}, other):
                linear, pivots = sp.Matrix([[factor.get(j, 0) for j in range(1, n+1)]+[factor.get(0, 0)]]).rref()
                if n in pivots:
                    leaves += 1
                    continue
                embedding, dimension = affine_embedding(linear, pivots, n)
                leaves += empty_branches(substitute(equations, embedding), dimension)
            return leaves
    raise AssertionError('Branch is unresolved')


def positive_control(left, right, fixed, quotient):
    # Form a known factorization by independent polynomial multiplication and verify
    # it passes the same projected equations with dense values on both factors.
    x = [1]+[1+(i % 3) for i in range(1, len(left))]
    y = [fixed]+[(-1)**i*(i+1) for i in range(1, len(right))]
    f = sp.Poly.from_dict(dict(zip(left, x)), VARIABLES)
    g = sp.Poly.from_dict(dict(zip(right, y)), VARIABLES)
    product = (f*g).as_dict()
    target = sum((v*quotient[m] for m, v in product.items()), sp.zeros(1, next(iter(quotient.values())).cols))
    values = x+y[1:]
    assert all(sum(c*values[i]*values[j] for (i, j), c in eq.items()) == 0
               for eq in factor_equations(left, right, fixed, target, quotient))


def main():
    _, denominators = base_family()
    fixed = denominators[0].coeff_monomial(ANCHOR)
    assert fixed == 2940 and all(d.coeff_monomial(ANCHOR) == 0 for d in denominators[1:])
    target, quotient = denominator_quotient(denominators)
    for degree, expected in enumerate((2, 3, 4, 5), start=1):
        charts = 0
        leaves = []
        for h, left in weight_blocks(degree).items():
            for k, right in weight_blocks(9-degree).items():
                if algebra.add_weight(h, k) != CHARACTER:
                    continue
                pairs = [(i, j) for i, s in enumerate(left) for j, t in enumerate(right)
                         if tuple(map(sum, zip(s, t))) == ANCHOR]
                if not pairs:
                    continue
                (i, j), = pairs
                f = [left[i], *left[:i], *left[i+1:]]
                g = [right[j], *right[:j], *right[j+1:]]
                positive_control(f, g, fixed, quotient)
                leaves.append(empty_branches(factor_equations(f, g, fixed, target, quotient), len(f)+len(g)-2))
                charts += 1
        assert charts == expected
        print('Degree', degree, 'anchored charts', charts, 'terminal contradictions', leaves, flush=True)


if __name__ == '__main__':
    main()
