"""Prove geometric emptiness of the unrestricted degree-seven obstruction system."""
from itertools import combinations_with_replacement as pairs_with_repetition
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from low_degree_corrections import hessian_columns, monomial_fields, quotient_columns
from octic_source_lift import algebra
from small_denominator_bound import add_weight, echelon, source, units, weight


def obstruction(fields, prime):
    weights = [weight(algebra.sub(m, units[i])) for i, m in fields]
    pairs = list(pairs_with_repetition(range(len(fields)), 2))
    hessian = hessian_columns(fields)
    rows = []
    for h in algebra.weights:
        selected = [k for k, (i, j) in enumerate(pairs) if add_weight(weights[i], weights[j]) == h]
        block = quotient_columns([hessian[k] for k in selected], 14, add_weight(weight(source), h), prime=prime)
        reduced, pivots = echelon(block, reduced=True, prime=prime)
        for row in reduced[:len(pivots)]:
            rows.append({pairs[selected[j]]: int(row[j]) for j in np.flatnonzero(row)})
    return weights, rows


def remove_powers(weights, rows, prime):
    data = [f'{prime} {len(weights)} {len(rows)}', *(' '.join(map(str, w)) for w in weights)]
    for row in rows:
        terms = ' '.join(f'{i} {j} {c}' for (i, j), c in row.items())
        data.append(f'{len(row)} {terms}')
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'septic-powers'
        subprocess.run(['c++', '-O3', '-std=c++17', str(Path(__file__).with_name('septic_power_membership.cpp')),
                        '-o', str(binary)], check=True)
        result = subprocess.run([str(binary)], input='\n'.join(data) + '\n', text=True,
                                capture_output=True, check=True).stdout.splitlines()
    for line in result[:-1]:
        print(line)
    label, *indices = result[-1].split()
    assert label == 'survivors'
    return [int(i) for i in indices]


def isolate_column(rows, remaining, group, prime):
    pairs = list(pairs_with_repetition(remaining, 2))
    outside = [pair for pair in pairs if not set(pair) <= group]
    inside = [pair for pair in pairs if set(pair) <= group]
    matrix = np.asarray([[row.get(term, 0) for term in outside + inside] for row in rows], dtype=np.int64)
    reduced, pivots = echelon(matrix, prime=prime)
    rank = sum(j < len(outside) for j in pivots)
    return reduced[rank:len(pivots), len(outside):]


def check_quintics(quadrics, prime):
    """All 126 quintics in five variables belong to the ideal of the six isolated quadrics."""
    pairs = list(pairs_with_repetition(range(5), 2))
    cubics = list(pairs_with_repetition(range(5), 3))
    monomials = list(pairs_with_repetition(range(5), 5))
    indices = {m: i for i, m in enumerate(monomials)}
    assert quadrics.shape == (6, len(pairs))
    products = np.zeros((len(cubics) * len(quadrics), len(monomials)), dtype=np.int64)
    for i, multiplier in enumerate(cubics):
        columns = [indices[tuple(sorted(multiplier + m))] for m in pairs]
        products[i * 6:(i + 1) * 6, columns] = quadrics
    assert len(echelon(products, prime=prime)[1]) == len(monomials) == 126


def verify(prime):
    print(f'Checking residue characteristic {prime}.', flush=True)
    assert algebra.multiplication_rank(7, prime=prime) == 666
    fields = [field for h in algebra.weights for field in monomial_fields(2, h, remove_euler=True)]
    weights, rows = obstruction(fields, prime)
    assert len(fields) == 120 and len(rows) == 921
    remaining = remove_powers(weights, rows, prime)
    diagonal = {i: algebra.sub(m, units[j]) for i, (j, m) in enumerate(fields) if m[j]}
    assert set(remaining) == set(diagonal) and len(remaining) == 30
    print('The 30 remaining coefficients are exactly the gauged diagonal fields.')
    for batch in ((1, 2, 3, 4), (0, 5)):
        removed = set()
        for a in batch:
            group = {i for i in remaining if diagonal[i] == units[a]}
            assert len(group) == 5
            check_quintics(isolate_column(rows, remaining, group, prime), prime)
            removed.update(group)
        remaining = [i for i in remaining if i not in removed]
        print('Input coordinates', batch, 'each give quintic rank 126 of 126.')
    assert not remaining
    print(f'Empty projective special fiber at {prime}.')


if __name__ == '__main__':
    for prime in (101, 103):
        verify(prime)
    print('Every degree-seven denominator is excluded.')
