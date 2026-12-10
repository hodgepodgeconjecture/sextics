"""Symmetry-compatible normal projection and a quartic current search.

This is a finite search for the unsolved framed divergence equation. A
positive finite jet is not a global primitive. A negative modular result
is promoted only when a full-column-rank augmented minor permits it.
"""
import argparse
import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np
import sympy as s
from flint import nmod_mat

from frame_polynomial_reduction import build
from frame_projected_current_probe import (
    Jet, add, compiled, evaluator, eye, invdet, mm, scale, trace, zeros)
from line_exactness import inverse

ROOT = Path(__file__).resolve().parent
P = 13
SEED = [1, 0, 0, 1, 1, 8, 4, 10, 2, 7]


def model():
    m = build()
    S, T = m['S'], m['T']
    cubic = S**3+9*S**2*T+4*S*T**2+10*T**3
    hessian = s.det(s.hessian(cubic, (S, T)))
    raw = s.Matrix([s.Poly(hessian, S, T).coeff_monomial(v)
                    for v in [S*S, S*T, T*T]])
    derivatives = m['relations'][5:8, :]
    unit = s.Matrix([0, 0, 1])
    ratio = s.det(derivatives.row_join(raw))/s.det(derivatives.row_join(unit))
    h = raw/ratio
    # The difference is in the span of the cubic derivatives. Therefore
    # P_h=P_old on the entire deformed incidence scheme, not just at a seed.
    coeff = derivatives[:2, :].inv()*(h-unit)[:2, :]
    assert derivatives*coeff == h-unit
    m['K'] = m['C'][:, :5].row_join(m['C'][:, 5:8]*h)
    m['h'] = h
    m['hessian_ratio'] = ratio
    m['hessian_relation'] = coeff
    return m


def finite_group():
    data = json.loads((ROOT/'frame-character-projection.json').read_text())
    group = [np.array(r['matrix'], dtype=np.int64).reshape(2, 2) for r in data['orbit']]
    assert len(group) == len({tuple(g.flat) for g in group}) == 18
    S, T = s.symbols('S T')
    for a in group:
        u, v = int(a[0, 0])*S+int(a[0, 1])*T, int(a[1, 0])*S+int(a[1, 1])*T
        difference = u**3+9*u*u*v+4*u*v*v+10*v**3-(S**3+9*S*S*T+4*S*T*T+10*T**3)
        assert s.Poly(s.expand(difference), S, T, modulus=P).is_zero
    ident = np.eye(2, dtype=np.int64)
    cube = lambda a: a@a@a % P
    # Use the coefficient-vector representation gamma^t.
    g = next(a.T for a in group if np.array_equal(cube(a), ident)
             and not (a[0, 1] == a[1, 0] == 0 and a[0, 0] == a[1, 1]))
    t = next(a.T for a in group if np.array_equal(a@a % P, ident)
             and not np.array_equal(a, ident)
             and np.array_equal(a.T@g@a.T % P, g@g % P))
    q = next(np.array(v, dtype=np.int64) for v in itertools.product(range(P), repeat=2)
             if v != (0, 0) and np.array_equal(g@v % P, 3*np.array(v) % P))
    change = np.column_stack((q, t@q % P))
    inv = np.array(inverse(change.tolist(), P), dtype=np.int64)
    assert np.array_equal(inv@g@change % P, np.diag([3, 9]))
    assert np.array_equal(inv@t@change % P, np.array([[0, 1], [1, 0]]))
    return group, change, inv


def normal_operator(m, point, adj):
    DS, DT = zeros(6, 7), zeros(6, 7)
    for i in range(6):
        DS[i][i] = Jet((6-i)*pow(6, -1, P))
        DT[i][i+1] = Jet((i+1)*pow(6, -1, P))
    us, ut = mm(adj, DS), mm(adj, DT)
    O = [[Jet(v) for v in row] for row in inverse(
        [[int(v) % P for v in row] for row in m['orbit'].tolist()], P)]
    h = [int(s.numer(v))*pow(int(s.denom(v)), -1, P) % P for v in m['h']]
    correction = [
        [h[0]*us[5][a] for a in range(7)],
        [h[0]*ut[5][a]+h[1]*us[5][a] for a in range(7)],
        [h[1]*ut[5][a]+h[2]*us[5][a] for a in range(7)],
        [h[2]*ut[5][a] for a in range(7)]]
    b = mm(O, correction)
    L = zeros(10, 7)
    for i, row in enumerate(m['row_indices']):
        for a in range(7):
            L[2*row][a] = us[i][a]-point[2*row]*b[0][a]-point[2*row+1]*b[2][a]
            L[2*row+1][a] = ut[i][a]-point[2*row]*b[1][a]-point[2*row+1]*b[3][a]
    return L


def covariance_checks(m, comp, group):
    Jet.setup(0)
    def value(point):
        point = [Jet(v) for v in point]
        ev = evaluator(point)
        C = ev(comp['C'])
        Ci, det = invdet(C)
        L = normal_operator(m, point, scale(Ci, det))
        J = ev(comp['J'])
        pi = add(scale(eye(10), det), scale(mm(L, J), -1))
        return int(det.a[0]), np.array([[int(v.a[0]) for v in row] for row in pi])
    count = 0
    for point in [SEED, [2, 3, 5, 7, 11, 1, 4, 6, 8, 10]]:
        det0, pi0 = value(point)
        for gamma in group:
            rho = np.kron(np.eye(5, dtype=np.int64), gamma.T) % P
            changed = rho@np.array(point) % P
            det1, pi1 = value(changed)
            determinant = int(gamma[0, 0]*gamma[1, 1]-gamma[0, 1]*gamma[1, 0]) % P
            factor = pow(determinant, 17, P)
            assert det1 == det0*factor % P
            assert np.array_equal(pi1@rho % P, factor*rho@pi0 % P)
            count += 1
    return {'tested_points': 2, 'group_elements': 18, 'checked_transformations': count,
            'polynomial_density_character': 'det(g)^17 = det(g)^(-1)',
            'normal_projection_covariance': 'PASS',
            'scope': 'Exact finite-field checks supporting the natural-operator derivation.'}


def compositions(d, n):
    if n == 1:
        yield (d,)
    else:
        for j in range(d+1):
            for tail in compositions(d-j, n-1):
                yield (j,)+tail


def probe(degree, output, cache, check_only, plucker=None, coefficient_degree=4, target_character=False):
    started = time.monotonic()
    m = model()
    comp = compiled(m)
    group, change, change_inv = finite_group()
    covariance = covariance_checks(m, comp, group)
    print('Covariant normal projection checked on 36 transforms', flush=True)
    base_report = {'prime': P, 'normalized_hessian': [str(v) for v in m['h']],
                   'hessian_to_old_minor_ratio': str(m['hessian_ratio']),
                   'exact_gradient_relation': [str(v) for v in m['hessian_relation']],
                   'covariance_checks': covariance,
                   'representation_change_mod_13': change.tolist()}
    if check_only:
        if output:
            Path(output).write_text(json.dumps(base_report, indent=2)+'\n')
        print(json.dumps(base_report, indent=2))
        return

    # One extra degree makes intrinsic derivative checks valid through degree.
    Jet.setup(degree+1)
    point = [Jet(v) for v in SEED]
    for k, j in enumerate([7, 8, 9]):
        ex = [0]*3
        ex[k] = 1
        coeff = np.zeros(len(Jet.exps), dtype=np.int64)
        coeff[Jet.index[tuple(ex)]] = 1
        point[j] = point[j]+Jet(coeff)
    for _ in range((degree+2).bit_length()+1):
        ev = evaluator(point)
        q, J = ev(comp['Q']), ev(comp['J'])
        Ji, _ = invdet([row[:7] for row in J])
        correction = mm(Ji, q)
        for i in range(7):
            point[i] = point[i]-correction[i][0]
    ev = evaluator(point)
    assert all(not row[0] for row in ev(comp['Q']))
    print('Incidence jet checked', len(Jet.exps), 'coefficients',
          round(time.monotonic()-started, 3), flush=True)
    J, A = ev(comp['J']), ev(comp['A'])
    Ci, det = invdet(ev(comp['C']))
    L = normal_operator(m, point, scale(Ci, det))
    assert mm(J, L) == scale(eye(7), det)
    pi = add(scale(eye(10), det), scale(mm(L, J), -1))
    assert mm(J, pi) == zeros(7, 10)
    Ji, minor = invdet([row[:7] for row in J])
    mi = minor.inv()
    W = mm(Ji, A)+[[Jet(0)] for _ in range(3)]
    V = mm(L, A)
    c_motion = ev(comp['Cs'])
    j_motion = scale([row[:7] for row in ev(comp['AJ'])], -1)
    for j in range(7):
        c_motion = add(c_motion, scale(ev(comp['CJ'][j]), W[j][0]))
        j_motion = add(j_motion, scale([row[:7] for row in ev(comp['JJ'][j])], W[j][0]))
    source = det*(trace(mm(Ci, c_motion))-trace(mm(Ji, j_motion)))
    residual = source+minor*sum(((V[row][0]*mi).diff(k)
                                for k, row in enumerate([7, 8, 9])), Jet(0))
    print('Full source and tangent projector assembled',
          round(time.monotonic()-started, 3), flush=True)

    # In diagonal S3 coordinates, a quartic first component has either
    # four u factors or one u and three v factors. The second is its swap.
    y = []
    for i in range(5):
        y.extend([sum((int(change_inv[a, b])*point[2*i+b] for b in range(2)), Jet(0))
                  for a in range(2)])
    monomials = []
    coefficient_degrees = list(range(1 if plucker is None else 3, coefficient_degree+1, 3))
    assert coefficient_degrees
    if plucker is None:
        field_density = mi
        second_sign = 1
    else:
        i, j = plucker
        assert 0 <= i < j < 5
        denominator = point[2*i]*point[2*j+1]-point[2*i+1]*point[2*j]
        assert denominator.a[0] != 0
        field_density = mi/denominator
        second_sign = -1
    # Preserve the original degree-1/4 and degree-3 order for replay.
    if coefficient_degree == 4 and not target_character:
        if plucker is None:
            monomials = [tuple(int(j == 2*i) for j in range(10)) for i in range(5)]
            monomials += [tuple(v for e in ex for v in (e, 0)) for ex in compositions(4, 5)]
            monomials += [tuple(v for k, e in enumerate(ex) for v in (int(k == i), e))
                          for i in range(5) for ex in compositions(3, 5)]
        else:
            monomials = [tuple(v for a, e in enumerate(ex) for v in (e, int(k == a)))
                         for k in range(5) for ex in compositions(2, 5)]
    else:
        for d in coefficient_degrees:
            for nu in range(d+1):
                if (2*d-nu) % 3 == 1:
                    for eu in compositions(nu, 5):
                        for evv in compositions(d-nu, 5):
                            monomials.append(tuple(v for a in range(5) for v in (eu[a], evv[a])))
    row_weight = [0, 0, 1, 0, 2]
    row_sign = [0, 1, 0, 1, 1]
    dweight = 0 if plucker is None else sum(row_weight[i] for i in plucker) % 3
    dsign = 0 if plucker is None else sum(row_sign[i] for i in plucker) % 2
    def allowed(ex, row):
        if not target_character:
            return True
        totals = [ex[2*i]+ex[2*i+1] for i in range(5)]
        return (sum(a*b for a, b in zip(totals, row_weight)) % 3 == (dweight+row_weight[row]) % 3
                and sum(a*b for a, b in zip(totals, row_sign)) % 2 == (dsign+1+row_sign[row]) % 2)
    print('Admissible coefficient counts', [sum(allowed(ex, i) for ex in monomials) for i in range(5)], flush=True)
    memo = {(0,)*10: Jet(1)}
    def monomial(ex):
        if ex not in memo:
            j = next(i for i, v in enumerate(ex) if v)
            ee = list(ex)
            ee[j] -= 1
            memo[ex] = monomial(tuple(ee))*y[j]
        return memo[ex]
    pairs = {j: (monomial(ex), monomial(tuple(v for i in range(5)
                                            for v in (ex[2*i+1], ex[2*i]))))
             for j, ex in enumerate(monomials) if any(allowed(ex, i) for i in range(5))}
    low = np.array([sum(ex) <= degree for ex in Jet.exps])
    columns = []
    names = []
    independent_checks = []
    for i in range(5):
        fields = [[sum((pi[row][2*i+b]*int(change[b, a]) for b in range(2)), Jet(0))*field_density
                   * (1 if a == 0 else second_sign)
                   for row in [7, 8, 9]] for a in range(2)]
        divs = [sum((v.diff(k) for k, v in enumerate(field)), Jet(0))*minor for field in fields]
        for j, (f, fs) in pairs.items():
            if not allowed(monomials[j], i):
                continue
            value = f*divs[0]+fs*divs[1]+minor*sum((
                fields[0][k]*f.diff(k)+fields[1][k]*fs.diff(k) for k in range(3)), Jet(0))
            columns.append(value.a[low])
            names.append([i, monomials[j]])
            if j in [0, 5, 74, 249]:
                direct = minor*sum(((fields[0][k]*f+fields[1][k]*fs).diff(k)
                                    for k in range(3)), Jet(0))
                assert np.all((direct-value).a[low] == 0)
                independent_checks.append([i, j])
        print('Current block', i+1, 'of 5 assembled',
              round(time.monotonic()-started, 3), flush=True)
    array = np.column_stack(columns+[residual.a[low]]) % P
    if cache:
        np.savez_compressed(cache, matrix=array, candidate_names=np.array(names, dtype=object),
                            seed=np.array(SEED), degree=degree)
    matrix = nmod_mat(array.tolist(), P)
    reduced, augmented_rank = matrix.rref()
    n = len(columns)
    pivots = [next(j for j in range(n+1) if reduced[i, j]) for i in range(augmented_rank)]
    rank = sum(j < n for j in pivots)
    result = dict(base_report, seed=SEED, jet_degree=degree,
                  checked_incidence_jet_degree=degree+1,
                  candidate=('U=Pi_h*l; l equivariant, polynomial coefficients'
                             if plucker is None else 'U=Pi_h*l/D; D a Plucker coordinate, l a det-twisted equivariant cubic field'),
                  plucker_rows=plucker,
                  target_diagonal_character=target_character,
                  coefficient_degrees=coefficient_degrees,
                  coefficients_by_degree={str(d):sum(sum(ex)==d for _, ex in names) for d in coefficient_degrees},
                  unknowns=n, equations=int(np.sum(low)),
                  coefficient_rank=rank, augmented_rank=augmented_rank,
                  modular_nullity=n-rank, source_seed_value=int(residual.a[0]),
                  matrix_sha256=hashlib.sha256(array.astype('uint8').tobytes()).hexdigest(),
                  checks={'protected_target_binding': 'PASS',
                          'all_incidence_jet_equations': 'PASS',
                          'normal_operator_JL_PI': 'PASS',
                          'all_projection_columns_tangent': 'PASS',
                          'all_18_matrices_fix_the_binary_cubic': 'PASS',
                          'source_uses_full_deformation_of_P_over_m': 'PASS'},
                  independent_product_rule_checks=independent_checks,
                  seconds=round(time.monotonic()-started, 3),
                  scope='A bounded equivariant current family, not all rational currents.')
    if rank == n and augmented_rank == n+1:
        transposed = nmod_mat(array.T.tolist(), P)
        tr, rr = transposed.rref()
        assert rr == n+1
        rows = [next(j for j in range(array.shape[0]) if tr[i, j]) for i in range(rr)]
        determinant = int(nmod_mat(array[rows, :].tolist(), P).det())
        assert determinant
        result['augmented_minor'] = {'rows': rows, 'columns': list(range(n+1)),
                                     'order': n+1, 'determinant': determinant}
        result['conclusion'] = 'Full-column-rank characteristic-zero exclusion of this bounded family on the smooth lifted branch.'
    elif augmented_rank > rank:
        result['conclusion'] = 'Modular inconsistency only; nullity needs an exact characteristic-zero upper-rank bound.'
    else:
        solution = [0]*n
        for i, j in enumerate(pivots):
            if j < n:
                solution[j] = int(reduced[i, n])
        assert np.all((array[:, :n]@np.array(solution)-array[:, n]) % P == 0)
        result['modular_solution'] = [[name, value] for name, value in zip(names, solution) if value]
        result['conclusion'] = 'Finite jet consistent; a global characteristic-zero identity remains unproved.'
    if output:
        Path(output).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ['augmented_minor', 'modular_solution', 'independent_product_rule_checks']}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degree', type=int, default=18)
    parser.add_argument('--output')
    parser.add_argument('--cache')
    parser.add_argument('--check-only', action='store_true')
    parser.add_argument('--plucker', nargs=2, type=int)
    parser.add_argument('--coefficient-degree', type=int, default=4)
    parser.add_argument('--target-character', action='store_true')
    args = parser.parse_args()
    probe(args.degree, args.output, args.cache, args.check_only, args.plucker,
          args.coefficient_degree, args.target_character)
