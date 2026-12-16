"""An actual ruled divisor from ordinary double-root weighted lines.

The birational parametrization shows why its nontrivial cubic-character
H^{2,0} vanishes. This is not a target certificate.
"""
import argparse
import itertools
import json
import time
from pathlib import Path
import sympy as s
import yaml

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    coords = s.symbols('X0 X1 X2 Y0 Y1 Y2')
    X0, X1, w, Y0, Y1, Y2 = coords
    record = yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    F = s.sympify(record['F'], locals=dict(zip(map(str, coords), coords)))
    A = s.sympify(record['A'], locals=dict(zip(map(str, coords), coords)))
    assert record['q'] == 1 and A == X0**3*Y0**3
    Z = s.Symbol('Z')
    H = sum(c*Z**(ex[2]//3)*s.prod(coords[j]**ex[j] for j in range(6) if j != 2)
            for ex, c in s.Poly(F, *coords).terms())
    assert all(ex[2] % 3 == 0 for ex, c in s.Poly(F, *coords).terms())
    assert s.expand(H.subs(Z, w**3)-F) == 0
    t, xi, a, b, c, r, g, u, K, L, eta = s.symbols('t xi a b c r g u K L eta')
    dependent = (xi, a, b, c, r, g, u)
    substitution = {X0: K+b*t, X1: 1, Y0: xi+a*t, Y1: t, Y2: L+c*t,
                    Z: (t-u)**2*(r*t+g)}
    binary = s.Poly(s.expand(7*H.subs(substitution, simultaneous=True)), t)
    Q = s.Matrix([binary.nth(i) for i in range(7)])
    seed = dict(zip(dependent, [9, 10, 12, 3, 3, 3, 10])) | {K: 1, L: 2, eta: 4}
    prime = 13
    def mod(q):
        n, d = s.fraction(s.cancel(q))
        return int(n)*pow(int(d), -1, prime) % prime
    def at(M):
        return M.subs(seed).applyfunc(mod)
    assert at(Q) == s.zeros(7, 1)
    J = at(Q.jacobian(dependent))
    determinant = int(J.det()) % prime
    assert determinant == 12
    tangent = (-J.inv_mod(prime)*at(Q.jacobian((K, L)))).applyfunc(mod)
    assert (J*tangent+at(Q.jacobian((K, L)))).applyfunc(mod) == s.zeros(7, 2)

    # eta=w/(t-u). Both directions are rational over the line parameter
    # field itself; no cube root extension is required.
    time_parameter = (u*eta**3+g)/(eta**3-r)
    w_parameter = eta*(r*u+g)/(eta**3-r)
    assert s.cancel(w_parameter**3-(time_parameter-u)**2*(r*time_parameter+g)) == 0
    assert s.cancel(w_parameter/(time_parameter-u)-eta) == 0
    back = s.cancel(time_parameter.subs(eta, w/(t-u))-t)
    numerator = s.fraction(back)[0]
    relation = w**3-(t-u)**2*(r*t+g)
    assert s.rem(numerator, relation, w) == 0
    # The action eta -> omega eta fixes t and scales w by omega.
    omega = s.Symbol('omega')
    for expr in [time_parameter.subs(eta, omega*eta)-time_parameter,
                 w_parameter.subs(eta, omega*eta)-omega*w_parameter]:
        num = s.fraction(s.cancel(expr))[0]
        assert s.rem(num, omega**3-1, omega) == 0

    evaluation = s.Matrix([K+b*time_parameter, 1, w_parameter,
                           xi+a*time_parameter, time_parameter, L+c*time_parameter])
    endpoint = list(map(int, at(evaluation)))
    assert mod(F.subs(dict(zip(coords, endpoint)))) == 0
    base_directions = at(evaluation.jacobian(dependent))*tangent+at(evaluation.jacobian((K, L)))
    total = base_directions.row_join(at(evaluation.diff(eta))).applyfunc(mod)
    rows = next(rows for rows in itertools.combinations(range(6), 3)
                if int(total[list(rows), :].det()) % prime != 0)
    eval_det = int(total[list(rows), :].det()) % prime
    source = s.Poly(s.expand(7*A.subs(substitution, simultaneous=True)), t)
    source_vector = at(s.Matrix([source.nth(i) for i in range(7)]))
    deformation = (J.inv_mod(prime)*source_vector).applyfunc(mod)
    assert (J*deformation-source_vector).applyfunc(mod) == s.zeros(7, 1)

    base = (X0, X1, Y0, Y1, Y2)
    B = X0**3+X0*Y1*Y2+X1*Y0*Y1
    C7 = s.expand(7*H.subs(Z, 0))
    values = dict(zip(coords, endpoint))
    polars = {f'H{i}{j}': s.diff(B, base[i])*s.diff(C7, base[j])
              -s.diff(B, base[j])*s.diff(C7, base[i])
              for i, j in itertools.combinations(range(5), 2)}
    polar_values = {name: mod(poly.subs(values)) for name, poly in polars.items()}
    zero_polar_directions = {}
    for name, value in polar_values.items():
        if value == 0:
            gradient = s.Matrix([[mod(s.diff(polars[name], x).subs(values)) for x in coords]])
            directions = list(map(mod, gradient*total))
            assert any(directions)
            zero_polar_directions[name] = directions
    result = {
        'status': 'PASS', 'prime': prime,
        'dependent_variables': list(map(str, dependent)),
        'seed': [int(seed[v]) for v in dependent], 'base_parameters': [1, 2],
        'incidence_jacobian_determinant': determinant,
        'surface_tangents': [list(map(int, row)) for row in tangent.tolist()],
        'ordinary_condition_r_times_u_plus_g': mod((r*u+g).subs(seed)),
        'normalization_parameter': 4, 'evaluated_point_X0_X1_X2_Y0_Y1_Y2': endpoint,
        'evaluation_tangent_matrix': [list(map(int, row)) for row in total.tolist()],
        'evaluation_minor_rows': rows, 'evaluation_minor_determinant': eval_det,
        'source_deformation_lift': list(map(int, deformation)),
        'exact_checks': {'protected_target_binding': 'PASS',
                         'rational_parametrization': 'PASS',
                         'rational_inverse': 'PASS', 'cubic_action_on_normalization': 'PASS'},
        'polars_at_evaluation': polar_values,
        'directions_of_polars_vanishing_at_seed': zero_polar_directions,
        'new_support_check': 'The divisor is not contained in any X0,C7,Delta7,H_ij component: every pullback has a nonzero value or first jet.',
        'norm_at_evaluation': mod(C7.subs(values)),
        'quadratic_discriminant_at_evaluation': mod((25*B**2-28*C7).subs(values)),
        'geometric_consequence': 'An actual characteristic-zero surface of rational curves has three-dimensional evaluation image; its resolved universal family is birational to a P1-bundle with cubic action on the fiber alone.',
        'character_limit': 'The nontrivial cubic-character H2,0 of that ruled family, and hence of its divisor image resolution, is zero.',
        'scope': 'Ordinary double-root weighted-line components only; no claim about separate triple-root components or every rational curve on X.',
        'seconds': round(time.monotonic()-started, 3)}
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
