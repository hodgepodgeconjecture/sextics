"""Test nontrivial diagonal characters fixed by the cubic deck transformation."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from low_degree_corrections import algebra, hessian_columns, monomial_fields, quotient_columns, source_weight
from octic_cover_slices import cubic_forms
from octic_support_grevlex import next_piece


def test_character(character, directory):
    # Use all monomials before choosing a support. Fixing an Euler gauge first
    # could drop representatives which are sparse in a different gauge.
    fields = monomial_fields(3, character)
    output = algebra.add_weight(source_weight, algebra.add_weight(character, character))
    quadrics = quotient_columns(hessian_columns(fields), 16, output)
    all_pairs = combinations_with_replacement(range(len(fields)), 2)
    index = {pair: j for j, pair in enumerate(all_pairs)}
    vanishing = Counter()
    for group in combinations(range(6), 3):
        variables = [a for a, (i, _) in enumerate(fields) if i in group]
        columns = [index[pair] for pair in combinations_with_replacement(variables, 2)]
        terms, forms = cubic_forms(quadrics[:, columns], len(variables), directory, reverse_lex=True)
        dimensions = [forms.shape[1]]
        for degree in range(4, 7):
            if not dimensions[-1]:
                break
            terms, forms = next_piece(terms, forms, len(variables), directory)
            dimensions.append(forms.shape[1])
        assert dimensions[-1] == 0, (character, group, dimensions)
        vanishing[2 + len(dimensions)] += 1
        print(character, group, dimensions, flush=True)
    return vanishing


if __name__ == '__main__':
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        characters = [h for h in algebra.weights if h[0] == 0 and any(h)]
        assert len(characters) == 5
        expected = {(0, 0, 1): (0, 16, 4), (0, 1, 0): (5, 15, 0),
                    (0, 1, 1): (2, 18, 0), (0, 2, 0): (0, 16, 4),
                    (0, 2, 1): (7, 12, 1)}
        for h in characters:
            counts = test_character(h, directory)
            assert sum(counts.values()) == 20 and tuple(counts[d] for d in (3, 4, 5)) == expected[h]
            print('First vanishing degrees:', h, sorted(counts.items()), flush=True)
