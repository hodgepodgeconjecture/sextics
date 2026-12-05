"""Exact families of coefficient relations before the degree-seven search.

Two sources of relations are used: incidence equations times linear fields,
and the exact projection kernel times invariant cubic scalars. Reynolds
projection preserves both identities. Modular independence of these known
exact relations supplies a characteristic-zero upper rank bound.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path
import numpy as np
import sympy as s
from flint import nmod_mat
from frame_covariant_current import model, finite_group, compositions

ROOT = Path(__file__).resolve().parent


def build_relations():
    m = model()
    xs, S, T = m['xs'], m['S'], m['T']
    _, change, inv = finite_group()
    yy = s.symbols('y0:10')
    substitution = {xs[2*i+a]: sum(int(change[a, b])*yy[2*i+b] for b in range(2))
                    for i in range(5) for a in range(2)}
    def terms(q):
        result = {}
        for ex, v in s.Poly(s.expand(q), *yy).terms():
            n, d = s.fraction(v)
            value = int(n)*pow(int(d), -1, 13) % 13
            if value:
                result[ex] = value
        return result
    Q = [terms(q.subs(m['sigma'], 0).subs(substitution, simultaneous=True)) for q in m['Q']]
    weights, signs = [0, 0, 1, 0, 2], [0, 1, 0, 1, 1]
    def character(ex):
        degree = [ex[2*i]+ex[2*i+1] for i in range(5)]
        return sum(a*b for a, b in zip(degree, weights)) % 3, sum(a*b for a, b in zip(degree, signs)) % 2
    monomials = []
    for d in [1, 4, 7]:
        for nu in range(d+1):
            if (2*d-nu) % 3 == 1:
                for u in compositions(nu, 5):
                    for v in compositions(d-nu, 5):
                        monomials.append(tuple(e for i in range(5) for e in (u[i], v[i])))
    names = [(i, ex) for i in range(5) for ex in monomials
             if character(ex) == (weights[i], (1+signs[i]) % 2)]
    index = {name: j for j, name in enumerate(names)}
    assert len(names) == 3454
    columns, labels = [], []
    def projected(row, poly, swap=False):
        out = {}
        for ex, value in poly.items():
            if swap:
                ex = tuple(v for i in range(5) for v in (ex[2*i+1], ex[2*i]))
            j = index.get((row, ex))
            if j is not None:
                out[j] = value
        return out
    for row in range(5):
        for component in range(2):
            for coordinate in range(10):
                for k, q in enumerate(Q):
                    shifted = {}
                    for ex, value in q.items():
                        exponent = list(ex)
                        exponent[coordinate] += 1
                        shifted[tuple(exponent)] = value
                    col = projected(row, shifted, swap=component == 1)
                    if col:
                        columns.append(col)
                        labels.append(['incidence_reynolds', row, component, coordinate, k])
    ideal_count = len(columns)

    # The exact kernel l0=(ordinary rows)*orbit_inverse(14 Z0+5 B(L)).
    lines = [xs[2*i]*S+xs[2*i+1]*T for i in range(5)]
    X1, Y1, X0, Y0, Y2 = lines
    cubic = S**3+9*S*S*T+4*S*T*T+10*T**3
    g = s.Poly(s.expand(14*cubic+5*(X0**3+X0*Y1*Y2+X1*Y0*Y1)), S, T)
    b = m['orbit'].inv()*s.Matrix([g.coeff_monomial(S**(3-i)*T**i) for i in range(4)])
    bm = s.Matrix([[b[0], b[1]], [b[2], b[3]]])
    first = []
    for i in range(5):
        pair = s.Matrix([[xs[2*i], xs[2*i+1]]])*bm
        value = sum(int(inv[0, j])*pair[j] for j in range(2))
        first.append(terms(value.subs(substitution, simultaneous=True)))
    scalars = []
    for ex in compositions(3, 5):
        left = tuple(v for e in ex for v in (e, 0))
        right = tuple(v for e in ex for v in (0, e))
        if character(left) == (0, 1):
            scalars.append((ex, [left, right]))
    assert len(scalars) == 8
    for ex, scalar_terms in scalars:
        col = {}
        for row in range(5):
            for a, value in first[row].items():
                for b in scalar_terms:
                    exponent = tuple(x+y for x, y in zip(a, b))
                    j = index[(row, exponent)]
                    col[j] = (col.get(j, 0)+value) % 13
        col = {j: v for j, v in col.items() if v}
        assert col
        columns.append(col)
        labels.append(['projection_kernel_times_invariant_cubic', ex])
    relation_matrix = nmod_mat(len(names), len(columns), 13)
    for j, column in enumerate(columns):
        for i, value in column.items():
            relation_matrix[i, j] = value
    reduced, relation_rank = relation_matrix.rref()
    selected = [next(j for j in range(len(columns)) if reduced[i, j]) for i in range(relation_rank)]
    tr_matrix = nmod_mat(relation_rank, len(names), 13)
    for i, col in enumerate(selected):
        for j, value in columns[col].items():
            tr_matrix[i, j] = value
    tr, rank = tr_matrix.rref()
    assert rank == relation_rank
    rows = [next(j for j in range(len(names)) if tr[i, j]) for i in range(rank)]
    values = [[columns[col].get(row, 0) for col in selected] for row in rows]
    determinant = int(nmod_mat(values, 13).det())
    assert determinant
    relation_minor = {'order': rank, 'determinant_mod_13': determinant,
                      'rows': rows, 'columns': selected, 'values': values,
                      'selected_generator_labels': [labels[i] for i in selected]}
    return names, columns, labels, ideal_count, relation_rank, relation_minor


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrix', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--minor-output', type=Path)
    parser.add_argument('--verify-minor', type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    names, columns, labels, ideal_count, relation_rank, relation_minor = build_relations()
    result = {'coefficient_count': len(names), 'incidence_relation_generators': ideal_count,
              'projection_kernel_cubic_generators': 8, 'known_exact_relations_rank_mod_13': relation_rank,
              'characteristic_zero_rank_upper_bound': len(names)-relation_rank,
              'known_relation_minor': relation_minor,
              'exact_relations_reason': 'Reynolds projections of Q_k*y_j*e_i vanish on incidence; invariant cubic multiples of the exactly proved l0 lie in ker(Pi_h).'}
    print(json.dumps({k: v for k, v in result.items() if k != 'known_relation_minor'}), flush=True)
    if args.matrix:
        data = np.load(args.matrix, allow_pickle=True)
        actual_names = [(int(i), tuple(ex)) for i, ex in data['candidate_names'].tolist()]
        assert actual_names == names
        array = data['matrix']
        digest = hashlib.sha256(array.astype('uint8').tobytes()).hexdigest()
        for column in columns:
            # Verify every generated exact relation against all computed jets.
            ids = list(column)
            values = np.array([column[i] for i in ids], dtype=np.int64)
            assert np.all(array[:, ids]@values % 13 == 0)
        if args.verify_minor:
            packet = json.loads(args.verify_minor.read_text())
            assert packet['matrix_sha256'] == digest
            selected, rows = packet['columns'], packet['rows']
        else:
            reduced, arank = nmod_mat(array.tolist(), 13).rref()
            selected = [next(j for j in range(array.shape[1]) if reduced[i, j]) for i in range(arank)]
            rank = sum(j < len(names) for j in selected)
            result.update(coefficient_rank_mod_13=rank, augmented_rank_mod_13=arank,
                          unexplained_modular_kernel_dimension=len(names)-rank-relation_rank)
            if not (rank == len(names)-relation_rank and arank == rank+1):
                result['conclusion'] = 'No characteristic-zero exclusion follows from these rank bounds; inspect the remaining kernel or a consistent source.'
                result['seconds'] = round(time.monotonic()-started, 3)
                args.output.write_text(json.dumps(result, indent=2)+'\n')
                print(json.dumps({k: v for k, v in result.items() if k != 'known_relation_minor'}, indent=2))
                return
            tr, trank = nmod_mat(array[:, selected].T.tolist(), 13).rref()
            assert trank == arank
            rows = [next(j for j in range(array.shape[0]) if tr[i, j]) for i in range(trank)]
        determinant = int(nmod_mat(array[np.ix_(rows, selected)].tolist(), 13).det())
        assert determinant != 0
        assert len(rows) > len(names)-relation_rank
        if args.verify_minor:
            assert determinant == packet['determinant']
        if args.minor_output:
            packet = {'prime': 13, 'rows': rows, 'columns': selected, 'order': len(rows),
                      'determinant': determinant, 'matrix_sha256': digest}
            args.minor_output.write_text(json.dumps(packet, separators=(',', ':'))+'\n')
        result.update(augmented_minor_order=len(rows), augmented_minor_determinant_mod_13=determinant,
                      matrix_sha256=digest, all_exact_relations_replayed_against_jets='PASS',
                      conclusion='Characteristic-zero exclusion of the target-character equivariant projected polynomial fields through coefficient degree seven on the selected smooth branch.')
    result['seconds'] = round(time.monotonic()-started, 3)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'known_relation_minor'}, indent=2))


if __name__ == '__main__':
    main()
