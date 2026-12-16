"""Exact projection kernel and a certified rank bound for the quartic probe."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import sympy as s
from flint import nmod_mat

from frame_covariant_current import model, finite_group

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrix', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--minor-output', type=Path)
    parser.add_argument('--verify-minor', type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    m = model()
    S, T, xs = m['S'], m['T'], m['xs']
    lines = [xs[2*i]*S+xs[2*i+1]*T for i in range(5)]
    X1, Y1, X0, Y0, Y2 = lines
    cubic = S**3+9*S**2*T+4*S*T**2+10*T**3
    g = 14*cubic+5*(X0**3+X0*Y1*Y2+X1*Y0*Y1)

    def coefficients(q, degree):
        poly = s.Poly(s.expand(q), S, T)
        return s.Matrix([poly.coeff_monomial(S**(degree-i)*T**i)
                         for i in range(degree+1)])

    b = m['orbit'].inv()*coefficients(g, 3)
    matrix_b = s.Matrix([[b[0], b[1]], [b[2], b[3]]])
    kernel = s.Matrix([s.expand(v) for i in range(5)
                       for v in s.Matrix([[xs[2*i], xs[2*i+1]]])*matrix_b])
    # The nonzero degree-one part proves this is a genuine parameter relation.
    assert kernel.subs({x: 0 for x in xs}) == s.zeros(10, 1)
    linear = kernel.jacobian(xs).subs({x: 0 for x in xs})
    assert linear == s.eye(10)*s.Rational(14, 3)

    quad_basis = m['relations'][5:8, :].row_join(m['h'])
    assert quad_basis.det() != 0
    qs, qt = s.diff(g, S)/3, s.diff(g, T)/3
    cs = quad_basis.inv()*coefficients(qs, 2)
    ct = quad_basis.inv()*coefficients(qt, 2)
    assert s.expand(S*qs+T*qt-g) == 0
    # K*k_s = g*q_s minus the two incidence-derivative errors, exactly
    # in the ambient polynomial ring. No inversion of a variable is used.
    ks, kt = [], []
    for row in m['row_indices']:
        ks.append(-cs[0]*xs[2*row]-cs[1]*xs[2*row+1])
        kt.append(-ct[0]*xs[2*row]-ct[1]*xs[2*row+1])
    ks, kt = s.Matrix(ks+[cs[2]]), s.Matrix(kt+[ct[2]])
    K = m['K'].subs(m['sigma'], 0)
    E = m['E'].subs(m['sigma'], 0)
    checks = []
    for candidate, q, c in [(ks, qs, cs), (kt, qt, ct)]:
        difference = K*candidate-coefficients(g*q, 5)+E*s.Matrix(c[:2])
        assert difference.applyfunc(s.expand) == s.zeros(6, 1)
        checks.append('PASS')
    h = sum(m['h'][i]*S**(2-i)*T**i for i in range(3))
    zeta = h*(cs[2]*S+ct[2]*T)
    bz = m['orbit'].inv()*coefficients(zeta, 3)
    matrix_z = s.Matrix([[bz[0], bz[1]], [bz[2], bz[3]]])
    normal = s.zeros(10, 1)
    for i, row in enumerate(m['row_indices']):
        motion = s.Matrix([[xs[2*row], xs[2*row+1]]])*matrix_z
        normal[2*row] = ks[i]-motion[0]
        normal[2*row+1] = kt[i]-motion[1]
    assert (normal+kernel).applyfunc(s.expand) == s.zeros(10, 1)
    # Thus L(g^2)=-P*l on incidence. The chain rule also gives
    # J*l=-g^2 there, so (P I-L J)*l=0. This is stronger than div=0.
    print('Exact kernel identities checked', round(time.monotonic()-started, 3), flush=True)

    data = np.load(args.matrix, allow_pickle=True)
    array = data['matrix']
    names = data['candidate_names'].tolist()
    assert array.shape == (1330, 1251) and int(data['degree']) == 18
    digest = hashlib.sha256(array.astype('uint8').tobytes()).hexdigest()
    _, change, inv = finite_group()
    yy = s.symbols('y0:10')
    substitution = {xs[2*i+a]: sum(int(change[a, b])*yy[2*i+b] for b in range(2))
                    for i in range(5) for a in range(2)}
    polynomial_first = []
    for i in range(5):
        transformed = [sum(int(inv[a, b])*kernel[2*i+b] for b in range(2))
                       .subs(substitution, simultaneous=True) for a in range(2)]
        polys = []
        for expr in transformed:
            terms = {}
            for ex, value in s.Poly(s.expand(expr), *yy).terms():
                n, d = s.fraction(value)
                value = int(n)*pow(int(d), -1, 13) % 13
                if value:
                    terms[ex] = value
            polys.append(terms)
        swapped = {tuple(v for k in range(5) for v in (ex[2*k+1], ex[2*k])): value
                   for ex, value in polys[0].items()}
        assert swapped == polys[1]
        polynomial_first.append(polys[0])
    vector = np.array([polynomial_first[i].get(tuple(ex), 0) for i, ex in names], dtype=np.int64)
    assert sum(len(p) for p in polynomial_first) == int(np.count_nonzero(vector)) == 55
    assert np.any(vector) and np.all(array[:, :1250]@vector % 13 == 0)
    kernel_terms = [[int(j), int(vector[j])] for j in np.flatnonzero(vector)]

    if args.verify_minor:
        packet = json.loads(args.verify_minor.read_text())
        assert packet['matrix_sha256'] == digest
        rows, columns = packet['rows'], packet['columns']
    else:
        reduced, rank = nmod_mat(array.tolist(), 13).rref()
        assert rank == 1250
        columns = [next(j for j in range(1251) if reduced[i, j]) for i in range(rank)]
        assert columns[-1] == 1250
        tr, trank = nmod_mat(array[:, columns].T.tolist(), 13).rref()
        assert trank == rank
        rows = [next(j for j in range(1330) if tr[i, j]) for i in range(rank)]
    assert len(set(rows)) == len(set(columns)) == 1250
    determinant = int(nmod_mat(array[np.ix_(rows, columns)].tolist(), 13).det())
    assert determinant != 0
    if args.verify_minor:
        assert determinant == packet['determinant']
    if args.minor_output:
        packet = {'prime': 13, 'order': 1250, 'rows': rows, 'columns': columns,
                  'determinant': determinant, 'matrix_sha256': digest}
        args.minor_output.write_text(json.dumps(packet, separators=(',', ':'))+'\n')
    result = {
        'status': 'PASS', 'exact_quadratic_decomposition_checks': checks,
        'exact_normal_operator_on_g_squared': 'L(g^2)=-P*l modulo the incidence ideal',
        'exact_chain_rule': 'J*l=-g^2 modulo the incidence ideal',
        'exact_projection_kernel': '(P I-L J)*l=0 on incidence',
        'kernel_definition': 'g=14 Z0+5 B(L), b=orbit_inverse(g), l_i=(u_i,v_i)*b',
        'kernel_linear_part': '(14/3) times the ten-coordinate Euler field',
        'kernel_mod_13_nonzero_terms': kernel_terms,
        'kernel_jet_identity': 'PASS',
        'characteristic_zero_coefficient_rank_upper_bound': 1249,
        'augmented_minor_order': 1250,
        'augmented_minor_determinant_mod_13': determinant,
        'matrix_sha256': digest,
        'source_quartic_probe': 'frame-covariant-quartic-18.json',
        'conclusion': 'No equivariant l of homogeneous degrees 1 and 4 solves div_Omega(Pi_h*l)=R_h on the smooth characteristic-zero branch.',
        'scope': 'This excludes the specified 1250-parameter family only, not higher-degree polynomial or rational currents.',
        'seconds': round(time.monotonic()-started, 3)}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'kernel_mod_13_nonzero_terms'}, indent=2))


if __name__ == '__main__':
    main()
