"""Graded reverse lexicographic replay for the larger invariant octic support tests."""
import argparse
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_component_support import independent_equations, independent_rows, monomial_fields
from octic_cover_slices import cubic_forms, normal_forms
from octic_dyadic_model import integral_basis
from small_denominator_bound import echelon


def product_mod_101(left, right):
    """Accumulate exact dot products in short blocks before reducing each residue."""
    result = np.zeros((len(left), right.shape[1]), dtype=np.float32)
    for start in range(0, left.shape[1], 1200):
        block = slice(start, start + 1200)
        result += left[:, block].astype(np.float32) @ right[block].astype(np.float32)
        # Each dot product, including the carried residue, is below 2**24.
        result %= 101
    return result.astype(np.uint8)


def spans_columns(matrix):
    """Test full column rank at 101 by eliminating 96 pivot columns at a time."""
    rows, width = matrix.shape
    if rows < width:
        return False
    for start in range(0, width, 96):
        end = min(start+96, width)
        size = end-start
        scan = min(rows-start, 2*size)
        while True:
            _, pivots = echelon(matrix[start:start+scan, start:end].T, prime=101)
            if len(pivots) == size:
                break
            if scan == rows-start:
                return False
            scan = min(2*scan, rows-start)
        for i, pivot in enumerate(pivots):
            if i != pivot:
                a, b = start+i, start+pivot
                matrix[[a, b], start:] = matrix[[b, a], start:]
        if end == width:
            break
        identity = np.eye(size, dtype=np.int64)
        panel = np.column_stack((matrix[start:end, start:end], identity))
        inverse, _ = echelon(panel, reduced=True, prime=101)
        assert np.array_equal(inverse[:, :size], identity)
        top = product_mod_101(inverse[:, size:], matrix[start:end, end:]).astype(np.float32)
        for first in range(end, rows, 256):
            batch = slice(first, min(first+256, rows))
            update = matrix[batch, start:end].astype(np.float32) @ top
            # Offset by a multiple of 101. Every entry is an exact nonnegative
            # integer below 2**21, so rounding the quotient cannot cross a
            # multiple of 101. Division is exact at the multiples themselves.
            update *= -1
            update += 101*100*size
            update += matrix[batch, end:]
            update -= 101*np.floor(update/101)
            matrix[batch, end:] = update.astype(np.uint8)
    return True


def sample_spans(relations, width, count, directory):
    # For large dense samples avoid encoding each nonzero byte as a sparse
    # 32-bit index. Keep the established file-based route for larger buffers.
    if width < 10000 or width*count > 500_000_000:
        return not normal_forms(relations, width, directory, max_width=32768).shape[1]
    matrix = np.zeros((count, width), dtype=np.uint8)
    used = 0
    for columns, values in relations:
        matrix[used, columns] = values
        used += 1
    matrix = matrix[:used]
    np.random.default_rng(101).shuffle(matrix, axis=0)
    return spans_columns(matrix)


def next_piece(monomials, forms, n, directory):
    degree = len(monomials[0]) + 1
    terms = sorted(combinations_with_replacement(range(n), degree), key=lambda m: m[::-1])
    index = {m: j for j, m in enumerate(terms)}
    old_index = {m: j for j, m in enumerate(monomials)}
    basis = len(monomials) - 1 - np.argmax(forms[::-1] != 0, axis=0)
    assert np.array_equal(forms[basis], np.eye(len(basis)))
    independent = set(basis)
    products = np.array([[index[tuple(sorted((k,) + monomials[a]))] for a in basis] for k in range(n)])
    splits = []
    for term in terms:
        options = []
        for j, k in enumerate(term):
            if j and term[j-1] == k:
                continue
            a = old_index[term[:j] + term[j+1:]]
            if a not in independent:
                options.append((k, a))
        splits.append(options)
    candidates = [i for i, options in enumerate(splits) if not options]
    width = len(candidates)
    if not width:
        return terms, np.zeros((len(terms), 0), dtype=np.uint8)

    # Only variable times old basis monomials occur on the right of substitutions.
    needed = np.unique(products)
    position = np.full(len(terms), -1, dtype=int)
    position[needed] = np.arange(len(needed))
    assert np.all(position[candidates] >= 0)
    images = np.zeros((len(needed), width), dtype=np.uint8)
    images[position[candidates], np.arange(width)] = 1
    operands = position[products]
    supports = [np.flatnonzero(row) for row in forms]
    levels = np.zeros(len(terms), dtype=int)
    batches = defaultdict(list)
    comparisons = defaultdict(list)
    outside = defaultdict(list)
    for i in reversed(range(len(terms))):
        if not splits[i]:
            continue
        def cost(option):
            k, a = option
            children = products[k, supports[a]]
            return levels[children].max(initial=0), len(children)
        k, a = min(splits[i], key=cost)
        children = products[k, supports[a]]
        assert np.all(children > i)
        levels[i] = 1 + levels[children].max(initial=0)
        if position[i] >= 0:
            batches[levels[i], k].append((i, a))
        else:
            outside[k].append((i, a))
        for j, b in splits[i]:
            if (j, b) != (k, a):
                comparisons[k, j].append((i, a, b))

    def values(k, rows):
        matrix = forms[rows]
        active = np.flatnonzero(matrix.any(axis=0))
        return product_mod_101(matrix[:, active], images[operands[k, active]])

    for (_, k), group in sorted(batches.items()):
        for start in range(0, len(group), 128):
            i, a = np.array(group[start:start+128]).T
            images[position[i]] = values(k, a)

    def relations(groups):
        for (k, j), group in groups.items():
            for start in range(0, len(group), 128):
                i, a, b = np.array(group[start:start+128]).T
                left = np.zeros((len(i), width), dtype=np.int16)
                saved = position[i] >= 0
                left[saved] = images[position[i[saved]]]
                if not saved.all():
                    left[~saved] = values(k, a[~saved])
                for row in (left - values(j, b)) % 101:
                    active = np.flatnonzero(row)
                    if len(active):
                        yield active, row[active]

    if degree >= 5:
        # A full-rank subset already proves vanishing. A deficient subset only
        # triggers the full calculation and is never reported as the quotient.
        choices = [(key, i) for key, group in comparisons.items() for i in range(len(group))]
        count = min(len(choices), 2*width + 256)
        chosen = np.random.default_rng(101).choice(len(choices), count, replace=False)
        sample = defaultdict(list)
        for pick in chosen:
            key, i = choices[pick]
            sample[key].append(comparisons[key][i])
        if sample_spans(relations(sample), width, count, directory):
            return terms, np.zeros((len(terms), 0), dtype=np.uint8)

    change = normal_forms(relations(comparisons), width, directory, max_width=32768)
    result = np.zeros((len(terms), change.shape[1]), dtype=np.uint8)
    if change.shape[1]:
        for start in range(0, len(needed), 256):
            batch = slice(start, start+256)
            result[needed[batch]] = product_mod_101(images[batch], change)
        products_reduced = result[products]
        for k, group in outside.items():
            for start in range(0, len(group), 256):
                i, a = np.array(group[start:start+256]).T
                result[i] = product_mod_101(forms[a], products_reduced[k])
    return terms, result


def run_case(group, directory, through, transverse=None):
    if transverse is None:
        fields, rows = independent_equations(group)
    else:
        fields = [(i, m) for i, m in monomial_fields(3, (0, 0, 0))
                  if i in group and (m[i] or i in transverse)]
        rows = independent_rows(fields, 107)
        print('Allowed transverse components:', transverse, flush=True)
    n = len(fields) + 1
    quadrics = integral_basis(rows, 50, 1, prime=101)
    terms, forms = cubic_forms(quadrics, n, directory, reverse_lex=True)
    sizes = [forms.shape[1]]
    print(f'{group}: {n} parameters, {len(quadrics)} quadrics, degree 3: {sizes[0]}', flush=True)
    for degree in range(4, through+1):
        if not sizes[-1]:
            break
        terms, forms = next_piece(terms, forms, n, directory)
        sizes.append(forms.shape[1])
        print(f'Degree {degree}: {sizes[-1]}', flush=True)
    return sizes


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('support', choices=['0124', '0125', '0345', '1345', '2345'])
    parser.add_argument('--through', type=int, choices=range(3, 7), default=5)
    parser.add_argument('--allow-transverse', help='Only these components may be transverse, e.g. 13 on 1345.')
    args = parser.parse_args()
    transverse = args.allow_transverse
    if transverse is not None:
        if any(i not in args.support for i in transverse) or list(transverse) != sorted(set(transverse)):
            parser.error('--allow-transverse must be an ordered subset of the support.')
        transverse = tuple(map(int, transverse))
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        dimensions = run_case(tuple(map(int, args.support)), directory, args.through, transverse)
        expected = {'0125': [872, 34, 0], '0124': [1508, 2161, 0], '2345': [1845, 4290, 0],
                    '0345': [2212, 6814, 0]}
        if transverse is not None:
            tested = {'13': [925, 410, 4, 0], '14': [1225, 653, 0], '15': [652, 241, 0],
                     '34': [1225, 653, 14, 0], '35': [414, 209, 4, 0], '45': [575, 163, 0],
                      '135': [1548, 924, 4, 0]}
            expected = {'1345': tested[args.allow_transverse]} if args.allow_transverse in tested else {}
        if args.support in expected:
            assert dimensions == expected[args.support][:args.through-2]
