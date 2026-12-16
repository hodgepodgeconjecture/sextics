"""Reduce the surviving t=1 denominator chart to 29 free coordinates."""
import argparse
from itertools import combinations_with_replacement
import json
from math import gcd, prod
from pathlib import Path

BLOCKS = ((8, 19, 20), (7, 21))


def echelon_column(rows, j):
    pivot = min((r for r in rows if r[j]), key=lambda r: abs(r[j]).bit_length(), default=None)
    if pivot is None:
        return rows, None
    remaining = []
    for row in rows:
        if row is pivot:
            continue
        if row[j] == 0:
            remaining.append(row)
            continue
        common = gcd(pivot[j], row[j])
        a, b = pivot[j]//common, row[j]//common
        result = [a*x-b*y for x, y in zip(row, pivot, strict=True)]
        content = gcd(*result)
        remaining.append([x//content for x in result])
    return remaining, pivot


def primitives(affine, scalar, pairs):
    rows = affine['quadrics'] + [scalar['additional_quadric_when_t_nonzero']]
    assert len(rows) == 64 and affine['gauge'] == 'q1=0, q3=1'
    index = {m:i for i,m in enumerate(pairs)}
    result = []
    for terms in rows:
        row = [0]*len(pairs)
        for factors, coeff in terms:
            m = tuple(sorted(factors + [3]*(2-len(factors))))
            assert row[index[m]] == 0 and coeff
            row[index[m]] = coeff
        content = gcd(*row)
        result.append([v//content for v in row])
    return result


def solve_block(original, pairs, excluded, block):
    targets = [pairs.index((0, v)) for v in block]
    nuisance = [i for i, m in enumerate(pairs) if excluded.intersection(m) and i not in targets]
    order = nuisance + targets
    # Carry the row transformations and verify against the original 630 columns.
    rows = [[r[j] for j in order] + [int(i == k) for k in range(64)] for i,r in enumerate(original)]
    for j in range(len(nuisance)):
        rows, _ = echelon_column(rows, j)
    selected = []
    for j in range(len(nuisance), len(order)):
        rows, pivot = echelon_column(rows, j)
        assert pivot is not None
        selected.append(pivot)
    for i in reversed(range(len(selected))):
        for k in range(i):
            p, r = selected[i], selected[k]
            a, b = p[len(nuisance)+i], r[len(nuisance)+i]
            common = gcd(a, b)
            row = [(a//common)*x-(b//common)*y for x, y in zip(r, p, strict=True)]
            content = gcd(*row)
            selected[k] = [v//content for v in row]

    formulas = {}
    for var, solution in zip(block, selected, strict=True):
        weights = solution[-64:]
        coeff = [sum(w*v for w,v in zip(weights, col, strict=True)) for col in zip(*original)]
        content = gcd(*coeff)
        coeff = [v//content for v in coeff]
        terms = [(p, v) for p, v in zip(pairs, coeff, strict=True) if v]
        assert [p for p,v in terms if excluded.intersection(p)] == [(0, var)]
        divisor = coeff[pairs.index((0, var))]
        right = [([i for i in p if i], -v) for p, v in terms if p != (0, var)]
        formulas[var] = {'divisor':divisor, 'numerator':right}
    return formulas


def normalized_ordinary(affine):
    # A column multiplying a Koszul coordinate is homogeneous of degree one
    # in q. The scalar column is quadratic. Reinsert q3 before setting q0=1.
    normalized = []
    for monomial, row in affine['ordinary_rows']:
        entries = []
        for col, factors, value in row:
            degree = 2 if col == 129 else 1
            assert len(factors) <= degree and 3 not in factors
            factors = sorted([i for i in factors if i] + [3]*(degree - len(factors)))
            entries.append([col, factors, value])
        normalized.append([monomial, entries])
    assert len(normalized) == 1234
    return normalized


def reconstruct(affine, scalar, output=None):
    labels = [0, *range(2, 36)]
    pairs = list(combinations_with_replacement(labels, 2))
    original = primitives(affine, scalar, pairs)
    excluded, formulas = set(), {}
    for block in BLOCKS:
        excluded.update(block)
        formulas.update(solve_block(original, pairs, excluded, block))
    free = [v for v in labels if v and v not in excluded]
    assert len(free) == 29 and 3 in free
    order = [v for block in reversed(BLOCKS) for v in block]
    # Evaluate the graph and compare every ordinary row across the two affine
    # charts, including the rescaling of the 129 numerator coordinates.
    prime = 1009
    point = {v:3*v+2 for v in free}
    for v in order:
        data = formulas[v]
        point[v] = (sum(c*prod(point[i] for i in mon) for mon,c in data['numerator'])
                    * pow(data['divisor'], -1, prime)) % prime
    point[0] = 1
    old = {v:x*pow(point[3], -1, prime) % prime for v,x in point.items()}
    ordinary = normalized_ordinary(affine)
    for (_, before), (_, after) in zip(affine['ordinary_rows'], ordinary, strict=True):
        for (col, m, c), (j, n, d) in zip(before, after, strict=True):
            assert (c, col) == (d, j)
            degree = 2 if col == 129 else 1
            assert (prod(point[v] for v in n) -
                    point[3]**degree * prod(old[v] for v in m)) % prime == 0
    if output:
        quadrics = [[([i for i in m if i], v) for m, v in zip(pairs,r,strict=True) if v]
                    for r in original]
        data = {'gauge':'t=q0=1, q1=0, q3 nonzero', 'free':free,
                'evaluation_order':order, 'formulas':formulas, 'quadrics':quadrics,
                'ordinary_rows':ordinary, 'ordinary_scalar_column':129}
        output.write_text(json.dumps(data, separators=(',', ':'))+'\n')
    print('All five rational reconstruction identities and the 1234 ordinary rows verified.')
    print('Evaluate coordinates 7,21 before 8,19,20. There are 29 free denominator coordinates.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('affine', type=Path)
    parser.add_argument('scalar', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    reconstruct(json.loads(args.affine.read_text()), json.loads(args.scalar.read_text()), args.output)
