"""Compare the product-relaxed ordinary equation with the same-numerator condition."""
from itertools import chain, combinations
from pathlib import Path
from struct import pack
import subprocess
from tempfile import TemporaryDirectory

from low_degree_corrections import algebra, monomial_fields
from nonic_curvature import residue_points
from octic_equations import accumulate, cross
from octic_source_lift import hilbert


def koszul_fields(gradient, character):
    for i, j in combinations(range(6), 2):
        shift = algebra.add_weight(character, algebra.weight(algebra.add(algebra.units[i], algebra.units[j])))
        for m in algebra.monomials(5):
            if algebra.weight(m) == shift:
                field = [{} for _ in gradient]
                field[i] = algebra.shifted(gradient[j], m)
                field[j] = algebra.shifted(gradient[i], m, -1)
                yield field


def block(character, polynomial):
    numerator = algebra.add_weight(character, algebra.weight(algebra.source))
    output = algebra.add_weight(character, numerator)
    terms = [m for m in algebra.monomials(18) if algebra.weight(m) == output]
    multiples = [algebra.shifted(polynomial, m) for m in algebra.monomials(12)
                 if algebra.weight(m) == output]
    gradient = [algebra.derivative(polynomial, i) for i in range(6)]
    return (terms, multiples, list(koszul_fields(gradient, numerator)), gradient)


def rank(directory, terms, columns, prime, bound):
    position = {m: i for i, m in enumerate(terms)}
    path = directory / 'columns.bin'
    with path.open('wb') as stream:
        stream.write(pack('=3I', len(terms), prime, bound))
        for column in columns:
            entries = [prime * position[m] + c % prime for m, c in column.items() if c % prime]
            stream.write(pack(f'={1 + len(entries)}I', len(entries), *entries))
    return int(subprocess.check_output([directory / 'rank', path], text=True))


def single_numerator_bound(character, multiples, koszul):
    numerator = algebra.add_weight(character, algebra.weight(algebra.source))
    triples = 0
    for i, j, k in combinations(range(6), 3):
        term = algebra.add(algebra.add(algebra.units[i], algebra.units[j]), algebra.units[k])
        if algebra.add_weight(numerator, algebra.weight(term)) == (0, 0, 0):
            triples += 1
    euler_relations = len(monomial_fields(4, numerator, remove_euler=True))
    return len(multiples) + len(koszul) - triples - euler_relations


def check(directory, h, vector):
    fields = monomial_fields(4, h, remove_euler=True)
    fermat = {tuple(6 * x for x in u): 1 for u in algebra.units}
    terms, multiples, koszul, gradient = block(h, fermat)
    denominator = {}
    numerator = [{} for _ in algebra.units]
    for (i, m), c in zip(fields, vector, strict=True):
        if c:
            accumulate(denominator, algebra.shifted(gradient[i], m), int(c))
            numerator[i][algebra.add(m, algebra.source)] = int(c)
    columns = multiples + [cross(denominator, k) for k in koszul]
    cap = single_numerator_bound(h, multiples, koszul)
    coeff_rank = rank(directory, terms, columns, 5, cap + 1)
    aug_rank = rank(directory, terms, chain(columns, [cross(denominator, numerator)]), 5, cap + 1)
    assert (coeff_rank, aug_rank) == (cap, cap + 1)
    print(h, 'one numerator', coeff_rank, aug_rank, flush=True)

    terms, multiples, koszul, gradient = block(h, algebra.polynomial)
    products = (cross(algebra.shifted(gradient[i], m), k) for i, m in fields for k in koszul)
    target = algebra.add_weight(algebra.add_weight(h, h), algebra.weight(algebra.source))
    jacobian_rank = len(terms) - hilbert(18, target)
    relaxed_rank = rank(directory, terms, chain(multiples, products), 101, jacobian_rank)
    print(h, 'independent products', relaxed_rank, 'of', jacobian_rank, flush=True)
    return cap, relaxed_rank


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', directory / 'rank'], check=True)
        results = [check(directory, h, v) for h, v in residue_points()]
        assert [rank for _, rank in results] == [2360, 2360, 2267, 2265, 2258, 2264]
