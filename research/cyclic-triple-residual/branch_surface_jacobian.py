"""Projective singular scheme of B=C=0, with a structural rank bound.

The candidate ideal (Y1,X0^2,X1*Y0+X0*Y2,X1^6+Y0^6+Y2^6)
is a complete intersection of length 24.  The Jacobian ideal I is
contained in it over Q. Equality in one graded degree at least seven
therefore proves equality after saturation, without a modular-rank fallacy.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

import sympy as sp
import yaml
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent


def monomials(degree, n=5):
    if n == 1:
        yield (degree,)
    else:
        for value in range(degree + 1):
            for tail in monomials(degree - value, n - 1):
                yield (value, *tail)


def character(exp):
    return ((exp[0] + 2 * exp[4]) % 3, sum(exp[2:]) % 2)


def main(prime, degrees, output, minor_output=None, verify_minors=None):
    z = sp.symbols('X0 X1 Y0 Y1 Y2')
    X, x, y, a, b = z
    w = sp.Symbol('X2')
    record = yaml.safe_load((ROOT.parents[1] / 'data/cyclic-triple-residual/instance.rec').read_text())
    F = sp.sympify(record['F'])
    assert record['q'] == 1 and sp.sympify(record['A']) == X**3 * y**3
    B = X**3 + X*a*b + x*y*a
    C = sp.expand(7 * F.subs(w, 0))
    assert sp.expand(7 * F - 7 * w**6 - 5 * B * w**3 - C) == 0
    generators = [B, C] + [sp.expand(sp.diff(B, z[i])*sp.diff(C, z[j])
                                    - sp.diff(B, z[j])*sp.diff(C, z[i]))
                          for i in range(5) for j in range(i + 1, 5)]
    candidate = [a, X**2, x*y+X*b, x**6+y**6+b**6]
    gb = sp.groebner(candidate, *z, domain=sp.QQ)
    assert all(gb.reduce(g)[1] == 0 for g in generators)
    prepared = []
    for generator in generators:
        poly = sp.Poly(generator, *z)
        terms = [(exp, int(value) % prime) for exp, value in poly.terms()]
        label = character(terms[0][0])
        assert all(character(exp) == label for exp, _ in terms)
        prepared.append((poly.total_degree(), label, terms))
    saved = json.loads(Path(verify_minors).read_text()) if verify_minors else None
    if saved:
        assert saved['prime'] == prime
        degrees = [saved['degree']]
    results, certificates = [], []
    for degree in degrees:
        start = time.monotonic()
        rows_by_label = {(i,j): [] for i in range(3) for j in range(2)}
        for exp in monomials(degree):
            rows_by_label[character(exp)].append(exp)
        blocks, dimension = [], 0
        for label, rows in rows_by_label.items():
            index = {exp: i for i, exp in enumerate(rows)}
            columns = []
            for generator, (gdegree, glabel, terms) in enumerate(prepared):
                if degree < gdegree:
                    continue
                needed = ((label[0]-glabel[0]) % 3, (label[1]-glabel[1]) % 2)
                for multiplier in monomials(degree-gdegree):
                    if character(multiplier) == needed:
                        columns.append((generator, multiplier))
            if saved:
                certificate = next(item for item in saved['blocks'] if item['character'] == list(label))
                square = nmod_mat(certificate['rank'], certificate['rank'], prime)
                selected_rows = {row:i for i,row in enumerate(certificate['selected_rows'])}
                for j, original in enumerate(certificate['selected_columns']):
                    generator, multiplier = columns[original]
                    for exp, value in prepared[generator][2]:
                        product = tuple(a+b for a,b in zip(exp, multiplier))
                        row = index[product]
                        if row in selected_rows:
                            square[selected_rows[row],j] = value
                determinant = int(square.det())
                assert determinant == certificate['determinant'] != 0
                dimension += len(rows)-certificate['rank']
                blocks.append({'character': label, 'verified_minor_order': certificate['rank'],
                               'determinant': determinant})
                continue
            matrix = nmod_mat(len(rows), len(columns), prime)
            digest = hashlib.sha256()
            for j, (generator, multiplier) in enumerate(columns):
                for exp, value in prepared[generator][2]:
                    product = tuple(a+b for a,b in zip(exp, multiplier))
                    i = index[product]
                    matrix[i,j] = value
                    digest.update(f'{i},{j},{value};'.encode())
            if minor_output:
                reduced, rank = matrix.rref()
                selected_columns = [next(j for j in range(len(columns)) if reduced[i,j]) for i in range(rank)]
                transpose = nmod_mat(rank,len(rows),prime)
                for i, column in enumerate(selected_columns):
                    for j in range(len(rows)):
                        transpose[i,j] = matrix[j,column]
                tr, tr_rank = transpose.rref(inplace=True)
                assert tr_rank == rank
                selected_rows = [next(j for j in range(len(rows)) if tr[i,j]) for i in range(rank)]
                square = nmod_mat([[int(matrix[i,j]) for j in selected_columns] for i in selected_rows],prime)
                determinant = int(square.det())
                assert determinant
                certificates.append({'character': list(label), 'rank': rank,
                                     'selected_rows': selected_rows, 'selected_columns': selected_columns,
                                     'determinant': determinant, 'matrix_sha256': digest.hexdigest()})
            else:
                rank = matrix.rank()
            dimension += len(rows)-rank
            blocks.append({'character': label, 'rows': len(rows), 'columns': len(columns),
                           'rank': rank, 'quotient_dimension': len(rows)-rank,
                           'matrix_sha256': digest.hexdigest()})
        result = {'degree': degree, 'quotient_dimension': dimension, 'blocks': blocks,
                  'seconds': round(time.monotonic()-start, 3)}
        results.append(result)
        print(json.dumps({k:v for k,v in result.items() if k != 'blocks'}), flush=True)
        if degree >= 7 and dimension == 24:
            break
    packet = {'prime': prime, 'candidate_ideal': list(map(str,candidate)),
              'exact_containment_I_in_J': 'PASS over Q',
              'candidate_complete_intersection_degrees': [1,2,2,6],
              'candidate_length': 24, 'candidate_regularity': 7,
              'graded_checks': results,
              'equality_after_saturation_certified': any(r['degree'] >= 7 and r['quotient_dimension'] == 24 for r in results),
              'scope': 'Characteristic-zero equality follows only if the structural rank bound is attained.'}
    if output:
        Path(output).write_text(json.dumps(packet, indent=2)+'\n')
    if minor_output:
        assert len(degrees) == 1
        Path(minor_output).write_text(json.dumps({'prime': prime, 'degree': degrees[0],
                                                 'blocks': certificates}, separators=(',',':'))+'\n')
    if saved:
        assert dimension == 24
        print('Six independently reconstructed minors: PASS')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--prime', type=int, default=13)
    parser.add_argument('--degrees', type=int, nargs='+', default=[7,10,13,16,19])
    parser.add_argument('--output')
    parser.add_argument('--minor-output')
    parser.add_argument('--verify-minors')
    args = parser.parse_args()
    main(args.prime, args.degrees, args.output, args.minor_output, args.verify_minors)
