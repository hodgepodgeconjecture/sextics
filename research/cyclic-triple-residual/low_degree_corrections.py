"""Check all 18 degree-seven characters and two-coordinate invariant octic corrections."""
from itertools import combinations, combinations_with_replacement

import numpy as np

import small_denominator_bound as algebra
from octic_source_lift import field_coefficients, jacobian_rank, load_lift

P = algebra.P
source_weight = algebra.weight(algebra.source)


def monomial_fields(degree, character, remove_euler=False):
    return [(i, m) for i, unit in enumerate(algebra.units)
            for m in algebra.monomials(degree)
            if algebra.weight(algebra.sub(m, unit)) == character
            and not (remove_euler and i == 5 and m[5])]


def hessian_columns(fields, scale=1):
    columns = []
    for a, b in combinations_with_replacement(range(len(fields)), 2):
        i, m = fields[a]
        j, n = fields[b]
        hessian = algebra.derivative(algebra.gradient[i], j)
        shift = algebra.add(algebra.source, algebra.add(m, n))
        columns.append(algebra.shifted(hessian, shift, scale * (1 + (a != b))))
    return columns


def quotient_columns(columns, degree, character, prime=P):
    """Eliminate the Jacobian columns, checking their full characteristic-zero rank."""
    jacobian = algebra.jacobian_columns(degree, character)
    matrix = algebra.basis_matrix(jacobian + columns) % prime
    rank = 0
    for j in range(len(jacobian)):
        nonzero = np.flatnonzero(matrix[rank:, j])
        if not len(nonzero):
            continue
        pivot = rank + nonzero[0]
        matrix[[pivot, rank]] = matrix[[rank, pivot]]
        row = matrix[rank, j:] * pow(int(matrix[rank, j]), -1, prime) % prime
        tail = matrix[rank + 1:, j:]
        active = np.flatnonzero(tail[:, 0])
        tail[active] = (tail[active] - tail[active, :1] * row) % prime
        rank += 1
    assert rank == jacobian_rank(degree, character)
    return matrix[rank:, len(jacobian):]


def normal_forms(relations):
    """Express the ordered degree-d monomials in the nonpivot monomials."""
    rows, pivots = algebra.echelon(relations)
    free = sorted(set(range(relations.shape[1])) - set(pivots))
    forms = np.zeros((relations.shape[1], len(free)), dtype=np.int64)
    forms[free] = np.eye(len(free), dtype=np.int64)
    for i, j in reversed(list(enumerate(pivots))):
        forms[j] = -(rows[i, j + 1:] @ forms[j + 1:]) % P
    return free, forms


def next_degree(n, degree, free, forms):
    """Multiply all relations by the variables and compare overlapping reductions.

    Each pivot monomial rewrites into lexicographically later ones. Process
    products in reverse order. Different choices of the factor variable give
    all remaining relations on the candidate basis.
    """
    old = list(combinations_with_replacement(range(n), degree))
    new = list(combinations_with_replacement(range(n), degree + 1))
    old_index = {m: i for i, m in enumerate(old)}
    new_index = {m: i for i, m in enumerate(new)}
    splits = [[(k, old_index[m[:i] + m[i + 1:]]) for i, k in enumerate(m)
               if i == 0 or k != m[i - 1]] for m in new]
    free_set = set(free)
    candidates = [i for i, options in enumerate(splits)
                  if all(a in free_set for _, a in options)]
    reduced = np.zeros((len(new), len(candidates)), dtype=np.int64)
    reduced[candidates] = np.eye(len(candidates), dtype=np.int64)
    products = np.array([[new_index[tuple(sorted((k,) + old[b]))] for b in free]
                         for k in range(n)], dtype=np.int64)
    relations = []
    for i in reversed(range(len(new))):
        first = True
        for k, a in splits[i]:
            if a in free_set:
                continue
            value = forms[a] @ reduced[products[k]] % P
            if first:
                reduced[i] = value
                first = False
            else:
                difference = (value - reduced[i]) % P
                if np.any(difference):
                    relations.append(difference)
    if not relations:
        return candidates, reduced
    remaining, change = normal_forms(np.array(relations))
    return [candidates[i] for i in remaining], (reduced @ change) % P


def certify_empty(relations, n):
    free, forms = normal_forms(relations)
    dimensions = [len(free)]
    for degree in range(2, 5):
        if not free:
            break
        free, forms = next_degree(n, degree, free, forms)
        dimensions.append(len(free))
    assert not free, dimensions
    return dimensions


def septic_characters():
    for h in algebra.weights:
        fields = monomial_fields(2, h, remove_euler=True)
        output_weight = algebra.add_weight(source_weight, algebra.add_weight(h, h))
        quadrics = quotient_columns(hessian_columns(fields), 14, output_weight)
        print('Septic', h, len(fields), certify_empty(quadrics, len(fields)))


def octic_pairs():
    D, _, B = load_lift()
    fields = monomial_fields(3, (0, 0, 0))
    coefficients = field_coefficients(D)
    linear = []
    for i, m in fields:
        shift = algebra.add(algebra.source, m)
        derivative = algebra.shifted(algebra.derivative(coefficients, i), shift, -2)
        div = (algebra.shifted(coefficients, algebra.sub(shift, algebra.units[i]), m[i])
               if m[i] else {})
        linear.append({e: div.get(e, 0) + derivative.get(e, 0) for e in div.keys() | derivative.keys()})
    # gradient in the common module is for 7F. Divide out the seven for the
    # Hessian term to use the same normalization as the exact D,N identity.
    quadratic = hessian_columns(fields, -pow(7, -1, P))
    matrix = quotient_columns([field_coefficients(B), *linear, *quadratic], 16, source_weight)
    assert matrix.shape == (59, 820)
    assert len(algebra.echelon(matrix)[1]) == 59
    assert len(algebra.echelon(matrix[:, 1:1 + len(fields)])[1]) == 35
    assert len(algebra.echelon(matrix[:, :1 + len(fields)])[1]) == 36
    indices = {pair: j for j, pair in enumerate(combinations_with_replacement(range(1 + len(fields)), 2))}
    for pair in combinations(range(6), 2):
        # Keep every direction on the selected coordinates. An Euler gauge
        # fixed on coordinate five could otherwise remove a genuine direction.
        variables = [0] + [j + 1 for j, (i, _) in enumerate(fields) if i in pair]
        columns = [indices[t] for t in combinations_with_replacement(variables, 2)]
        print('Octic', pair, len(variables), certify_empty(matrix[:, columns], len(variables)))


if __name__ == '__main__':
    septic_characters()
    octic_pairs()
