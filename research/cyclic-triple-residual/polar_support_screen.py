"""Complete conical systems for new gradient-minor polar divisors.

The sector mode includes every degree-six source in the protected diagonal
character, not just A. Nonzero minors prove characteristic-zero lower rank
bounds; a modular rank deficit alone proves no characteristic-zero exclusion.
Existing research scripts and the protected target are never modified.
"""
import argparse
import hashlib
import itertools
import json
import time
from pathlib import Path

import sympy as s
import yaml
from flint import nmod_mat

from conical_support_screen import compositions, char

ROOT = Path(__file__).resolve().parent


def build(support, prime, sector):
    z = s.symbols('X0 X1 Y0 Y1 Y2')
    X, x, y, a, b = z
    w = s.Symbol('X2')
    B = X**3 + X*a*b + x*y*a
    C = 7*sum(t**6 for t in z) + 5*(X**3*x*y*a + X**2*y*a*b**2 + X*x*a**3*b)
    record = yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    F = s.sympify(record['F'], locals={str(t): t for t in (*z, w)})
    assert s.expand(7*F - (7*w**6 + 5*B*w**3 + C)) == 0
    assert record['q'] == 1 and s.sympify(record['A']) == X**3*y**3
    polars = {f'H{i}{j}': s.diff(B, z[i])*s.diff(C, z[j])
              - s.diff(B, z[j])*s.diff(C, z[i])
              for i, j in itertools.combinations(range(5), 2)}
    options = dict(polars, C=C, Delta=25*B**2 - 28*C, X=X)
    factors = support.split('*')
    assert all(f in options for f in factors), factors
    D = s.Poly(s.prod(options[f] for f in factors), *z)
    assert not D.is_zero
    degree = D.total_degree()

    def terms(poly):
        return {ex: int(c) for ex, c in s.Poly(poly, *z).terms() if c}

    dt = terms(D.as_expr())
    dchar = char(next(iter(dt)))
    assert all(sum(ex) == degree and char(ex) == dchar for ex in dt)
    Cj = [terms(s.diff(C, t)) for t in z]
    Bj = [terms(s.diff(B, t)) for t in z]
    cross = [terms(14*s.diff(C, t) - 25*B*s.diff(B, t)) for t in z]
    DBj = [terms(D.as_expr()*s.diff(B, t)) for t in z]
    columns, metadata = [], []

    def append(kind, j, ex):
        column = {}

        def put(block, ex2, value):
            key = block, ex2
            column[key] = (column.get(key, 0) + value) % prime

        def product(block, poly, factor=1):
            for ee, value in poly.items():
                put(block, tuple(a+b for a, b in zip(ex, ee)), factor*value)

        def divergence(block, factor=1):
            for ee, value in dt.items():
                coefficient = factor*value*(ex[j] - ee[j])
                if coefficient:
                    exponent = [a+b for a, b in zip(ex, ee)]
                    exponent[j] -= 1
                    assert min(exponent) >= 0
                    put(block, tuple(exponent), coefficient)

        if kind == 'U':
            product(0, Cj[j])
            product(1, Bj[j], 70)
            divergence(3, 42)
        else:
            product(1, cross[j])
            divergence(2)
            product(3, DBj[j], -5)
        columns.append({k: v for k, v in column.items() if v})
        metadata.append((kind, j, ex))

    for kind, deg in [('U', degree+1), ('V', degree-2)]:
        for j in range(5):
            jc = char(tuple(int(i == j) for i in range(5)))
            target = ((dchar[0]+jc[0]) % 3, (dchar[1]+1+jc[1]) % 2)
            for ex in compositions(deg):
                if char(ex) == target:
                    append(kind, j, ex)

    source_metadata = ([(power, ex) for power, deg in [(0, 6), (3, 3)]
                        for ex in compositions(deg) if char(ex) == (0, 1)]
                       if sector else [(0, (3, 0, 3, 0, 0))])
    source_columns = []
    for power, ex in source_metadata:
        scale, block = (7, 0) if power == 0 else (98, 1)
        source_columns.append({(block, tuple(a+b for a, b in zip(ex, ee))):
                               scale*value % prime for ee, value in dt.items()
                               if scale*value % prime})
    keys = sorted(set().union(*(set(c) for c in columns+source_columns)))
    row_index = {key: i for i, key in enumerate(keys)}
    matrix = nmod_mat(len(keys), len(columns)+len(source_columns), prime)
    digest = hashlib.sha256()
    for j, col in enumerate(columns+source_columns):
        for key, value in sorted(col.items()):
            i = row_index[key]
            matrix[i, j] = value
            digest.update(f'{i},{j},{value};'.encode())

    # Independent exact Jacobian-space calculation in the whole source sector.
    # Its generators are Z_j F_i of this same diagonal character. Their
    # divergences vanish, so they have denominator-one certificates.
    allz = (*z, w)
    sector_basis = [(power, ex) for power, deg in [(0, 6), (3, 3)]
                    for ex in compositions(deg) if char(ex) == (0, 1)]
    sector_index = {(*ex, power): k for k, (power, ex) in enumerate(sector_basis)}
    jac_columns, jac_labels = [], []
    for i, t in enumerate(allz):
        for j, v in enumerate(allz):
            poly = s.Poly(v*s.diff(7*F, t), *allz)
            if all(ex in sector_index for ex, c in poly.terms() if c):
                assert i != j  # divergence of Z_j partial_i is zero
                col = [0]*len(sector_basis)
                for ex, c in poly.terms():
                    col[sector_index[ex]] = int(c)
                jac_columns.append(col)
                jac_labels.append((str(t), str(v)))
    jac = s.Matrix.hstack(*(s.Matrix(c) for c in jac_columns))
    jac_rank = jac.rank()
    report = {
        'support': support, 'polynomial': str(D.as_expr()), 'degree': degree,
        'prime': prime, 'sector_mode': sector, 'unknowns': len(columns),
        'rows': len(keys), 'source_columns': len(source_columns),
        'source_metadata': source_metadata, 'jacobian_generators': jac_labels,
        'jacobian_rank_over_Q': jac_rank,
        'sector_dimension': len(sector_basis),
        'primitive_sector_dimension': len(sector_basis)-jac_rank,
        'matrix_sparse_sha256': digest.hexdigest(),
        'scope': 'Complete fixed-support equations; modular rank deficits alone do not lift.'}
    return matrix, columns+source_columns, keys, report


def extract_minor(columns, keys, chosen_columns, prime):
    indices = {key: i for i, key in enumerate(keys)}
    transposed = nmod_mat(len(chosen_columns), len(keys), prime)
    for i, j in enumerate(chosen_columns):
        for key, value in columns[j].items():
            transposed[i, indices[key]] = value
    reduced, rank = transposed.rref(inplace=True)
    assert rank == len(chosen_columns)
    rows = [next(j for j in range(len(keys)) if reduced[i, j]) for i in range(rank)]
    square = nmod_mat(rank, rank, prime)
    for j, col in enumerate(chosen_columns):
        for i, row in enumerate(rows):
            square[i, j] = columns[col].get(keys[row], 0)
    determinant = int(square.det())
    assert determinant
    return {'rows': rows, 'columns': chosen_columns, 'order': rank,
            'determinant': determinant}


def run(support, prime, sector, output, minor_output):
    start = time.monotonic()
    matrix, columns, keys, report = build(support, prime, sector)
    n = report['unknowns']
    print(json.dumps({k: report[k] for k in ['support', 'degree', 'unknowns',
                     'rows', 'source_columns', 'primitive_sector_dimension']}), flush=True)
    reduced, total_rank = matrix.rref(inplace=True)
    pivots = [next(j for j in range(len(columns)) if reduced[i, j])
              for i in range(total_rank)]
    rank = sum(j < n for j in pivots)
    source_rank = total_rank-rank
    report.update(coefficient_rank=rank, augmented_rank=total_rank,
                  coefficient_nullity=n-rank, source_quotient_rank=source_rank,
                  elapsed_seconds=round(time.monotonic()-start, 3))
    target = report['source_metadata'].index((0, (3, 0, 3, 0, 0)))
    target_consistent = all(reduced[i, n+target] == 0 for i in range(rank, total_rank))
    report['target_consistent_mod_prime'] = target_consistent
    if sector:
        report['supported_sector_dimension_mod_prime'] = (
            report['primitive_sector_dimension']-source_rank)
        assert report['supported_sector_dimension_mod_prime'] >= 0
    # With full coefficient column rank, this maximal augmented minor plus
    # known trivial Jacobian sources proves the WHOLE sector exclusion over Q.
    exact_zero = (sector and rank == n
                  and source_rank == report['primitive_sector_dimension'])
    report['full_column_rank_zero_sector'] = exact_zero
    if minor_output:
        minor = extract_minor(columns, keys, pivots, prime)
        minor.update(support=support, prime=prime, sector=sector,
                     matrix_sparse_sha256=report['matrix_sparse_sha256'])
        Path(minor_output).write_text(json.dumps(minor, separators=(',', ':'))+'\n')
        report['verified_minor'] = {k: minor[k] for k in ['order', 'determinant']}
    if output:
        Path(output).write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: v for k, v in report.items()
                      if k not in ['source_metadata', 'polynomial']}, indent=2), flush=True)


def replay(path, output):
    start = time.monotonic()
    packet = json.loads(Path(path).read_text())
    _, columns, keys, report = build(packet['support'], packet['prime'], packet['sector'])
    assert report['matrix_sparse_sha256'] == packet['matrix_sparse_sha256']
    order = packet['order']
    assert len(packet['rows']) == len(packet['columns']) == order
    assert len(set(packet['rows'])) == len(set(packet['columns'])) == order
    square = nmod_mat(order, order, packet['prime'])
    for j, col in enumerate(packet['columns']):
        for i, row in enumerate(packet['rows']):
            square[i, j] = columns[col].get(keys[row], 0)
    determinant = int(square.det())
    assert determinant == packet['determinant'] and determinant != 0
    result = {'support': packet['support'], 'order': order, 'prime': packet['prime'],
              'determinant': determinant, 'status': 'PASS',
              'elapsed_seconds': round(time.monotonic()-start, 3)}
    if output:
        Path(output).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support', default='H13')
    parser.add_argument('--prime', type=int, default=13)
    parser.add_argument('--sector', action='store_true')
    parser.add_argument('--output')
    parser.add_argument('--minor-output')
    parser.add_argument('--verify-minor')
    args = parser.parse_args()
    if args.verify_minor:
        replay(args.verify_minor, args.output)
    else:
        run(args.support, args.prime, args.sector, args.output, args.minor_output)
