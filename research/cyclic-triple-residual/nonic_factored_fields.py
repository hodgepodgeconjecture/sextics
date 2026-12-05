"""Test common factors of the degree-seven gradient syzygy required by the source."""
import sympy as sp

from nonic_base_denominators import CHARACTER, base_family
from nonic_base_fields import field_family
from nonic_classes import sparse_integer_rank
from nonic_field_elimination import affine_embedding, contradiction, integer_vector, linear_consequences, primitive, substitute
from nonic_gradient_syzygies import weight_blocks
from nonic_sparse_corrections import algebra


def euler_divergence(coordinates):
    """Rows give the coefficients of E div(s) on the monomial field basis."""
    position = {term: k for k, term in enumerate(coordinates)}
    matrix = sp.zeros(len(coordinates))
    for k, (i, t) in enumerate(coordinates):
        if t[i]:
            for j in range(5):
                u = list(t)
                u[i] -= 1
                u[j] += 1
                matrix[k, position[j, tuple(u)]] += t[i]
    return matrix


def integer_equation(row):
    keys = list(row)
    return {keys[i]: v for i, v in integer_vector(list(row.values())).items()}


def quadratic_factor_test(family, coordinates, operator):
    # For nonzero homogeneous q in the only possible quadratic character, test s=hq.
    weight = (0, 0, 1)
    terms = weight_blocks(2)[weight]
    output_weight = algebra.add_weight(CHARACTER, algebra.weight(algebra.source))
    multipliers = [m for m in algebra.monomials(5, n=5)
                   if algebra.add_weight(weight, algebra.weight((*m[:2], 0, *m[2:]))) == output_weight]
    assert (len(terms), len(multipliers)) == (16, 19)
    directions = family[1:, :]
    pivots = [next(j for j, c in enumerate(row) if c) for row in directions.tolist()]
    free = [j for j in range(directions.cols) if j not in pivots]
    identity = sp.eye(directions.cols)
    quotient = identity[:, free] - identity[:, pivots]*directions[:, free]
    image = (2*identity - operator)*quotient
    target = 2*family[0, free]
    position = {t: j for j, t in enumerate(coordinates)}
    blocks = []
    for m in multipliers:
        rows = [position[i, tuple(map(sum, zip(m, s)))] for i, s in terms]
        blocks.append(image[rows, :])

    anchor = multipliers.index((2, 1, 1, 0, 1))
    columns = [integer_vector(block.row(j)) for k, block in enumerate(blocks) if k != anchor
               for j in range(block.rows)]
    assert (sparse_integer_rank(columns), sparse_integer_rank([*columns, integer_vector(target)])) == (86, 87)

    # Its coefficient in h is nonzero. Renormalize h there and absorb its scale in q.
    order = [anchor] + [k for k in range(len(blocks)) if k != anchor]
    equations = [{(0, 0): -c} if c else {} for c in target]
    for k, block_number in enumerate(order):
        for i, row in enumerate(blocks[block_number].tolist()):
            key = (0, i+1) if not k else (i+1, len(terms)+k)
            for j, v in enumerate(row):
                if v:
                    equations[j][key] = v
    equations = [integer_equation(r) for r in equations if r]
    assert contradiction(equations, 34)
    print('All products of one quadratic gradient syzygy and an arbitrary quintic fail the affine field test.', flush=True)


def divisible_chart(family, coordinates, divisor):
    forbidden = [j for j, (_, t) in enumerate(coordinates) if any(a > b for a, b in zip(divisor, t))]
    kernel = family[:, forbidden].T.nullspace()
    anchor = next((j for j, v in enumerate(kernel) if v[0]), None)
    if anchor is None:
        return None
    origin = kernel[anchor]/kernel[anchor][0]
    combinations = sp.Matrix.hstack(origin, *(v-v[0]*origin for j, v in enumerate(kernel) if j != anchor))
    return combinations.T*family


def divided_equations(denominators, fields, coordinates, divisor):
    equations = {}
    for j in range(fields.rows):
        for k, field_coefficient in integer_vector(fields.row(j)).items():
            i, t = coordinates[k]
            m = tuple(a-b for a, b in zip(t, divisor))
            assert min(m) >= 0
            for a, d in enumerate(denominators):
                key = (a, len(denominators)-1+j) if j else (0, a)
                for s, value in d.items():
                    if s[i]:
                        out = list(map(sum, zip(s, m)))
                        out[i] -= 1
                        row = equations.setdefault(tuple(out), {})
                        row[key] = row.get(key, 0) + field_coefficient*value*s[i]
    return [r for row in equations.values() if (r := primitive(row))]


def monomial_tests(denominators, family, coordinates, operator):
    syzygies = family*(9*sp.eye(operator.rows) - operator)
    results = {
        4: (68, 2, []),
        3: (32, 2, [((1, 0, 2, 0, 0), 23)]),
        2: (12, 1, [((0, 0, 2, 0, 0), 42), ((1, 0, 1, 0, 0), 48)]),
        1: (3, 0, [((0, 0, 1, 0, 0), 83), ((1, 0, 0, 0, 0), 101)]),
    }
    for degree, expected in results.items():
        first_failures, joint_failures, unresolved = 0, 0, []
        for m in algebra.monomials(degree, n=5):
            chart = divisible_chart(syzygies, coordinates, m)
            if chart is None:
                first_failures += 1
                continue
            equations = divided_equations(denominators, chart, coordinates, m)
            if contradiction(equations, len(denominators)+chart.rows-2):
                joint_failures += 1
            else:
                unresolved.append((m, chart.rows-1))
                if degree == 3:
                    n = len(denominators)+chart.rows-2
                    for rank, count in ((278, 3), (276, 1)):
                        linear, pivots, quadratic_rank = linear_consequences(equations, n)
                        assert (quadratic_rank, len(pivots)) == (rank, count) and n not in pivots
                        embedding, n = affine_embedding(linear, pivots, n)
                        equations = substitute(equations, embedding)
                    assert n == 46 and len(equations) == 283
        assert (first_failures, joint_failures, unresolved) == expected
        print('Monomial degree', degree, 'first and joint exclusions, unresolved:', expected, flush=True)


if __name__ == '__main__':
    chart, basis = base_family()
    family, coordinates = field_family(chart)
    operator = euler_divergence(coordinates)
    # The two scaled transformations compose to 18 times the identity.
    identity = sp.eye(len(coordinates))
    assert (2*identity-operator)*(9*identity-operator) == 18*identity
    quadratic_factor_test(family, coordinates, operator)
    denominators = [{m: int(v) for m, v in d.clear_denoms()[1].terms() if v} for d in basis]
    monomial_tests(denominators, family, coordinates, operator)
