"""Independent polynomial replay of the special-line local obstruction.

Uses full SymPy polynomial products, rather than the truncated jet engine
or the modular matrix solver that discovered the witness.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent


def geometric_identities(F, zz):
    S, T, c, e = sp.symbols('S T c e')
    k = sp.Rational(5, 7)
    line = [S, c * T, -S, T, 0, e * S]
    sub = dict(zip(zz, line))
    ideal = sp.groebner([c**6 + 1, 7 * e**6 + 9], c, e, S, T, domain=sp.QQ)
    assert ideal.reduce(sp.expand(F.subs(sub)))[1] == 0
    expected = [6 * c**5 * T**5, -sp.Rational(27, 7) * S**5,
                k * e**2 * S**4 * T - k * e * S**5, 6 * e**5 * S**5]
    assert all(sp.expand(sp.diff(F, zz[j]).subs(sub) - value) == 0
               for j, value in zip([1, 2, 4, 5], expected))
    row = sp.Matrix([[T**5, S**5, S**4 * T, 0]])
    k1 = sp.Matrix([0, 0, 0, 1])
    k0 = sp.Matrix([0, -T, S, 0])
    km3 = sp.Matrix([S**4, 0, -T**4, 0])
    assert row * sp.Matrix.hstack(k1, k0, km3) == sp.zeros(1, 3)
    # The cross product is the normal map; it has no common zero on P1.
    assert sp.Matrix(k0[:3, :]).cross(sp.Matrix(km3[:3, :])) == sp.Matrix([T**5, S**5, S**4 * T])
    lift_difference = sp.Matrix([S**3 / T**2, -T**3 / S**2, 0, 0])
    assert all(sp.cancel(value) == 0 for value in
               lift_difference - (T**2 / S**2) * k0 - km3 / (S * T**2))
    assert sp.cancel(T / (S * T**2) - 1 / (S * T)) == 0
    return {'exact_line_incidence_over_Qce': 'PASS',
            'four_normal_gradients': 'PASS',
            'normal_bundle_syzygies_and_maximal_minors': 'PASS',
            'target_connecting_cocycle': 'PASS',
            'nonzero_normal_pairing_residue': 'PASS'}


def replay(path, F, zz):
    payload = json.loads(Path(path).read_text())
    p, c, e, degree = (payload[key] for key in ['prime', 'c', 'e', 'jet_order'])
    u, n, t = sp.symbols('u n t')
    def poly(expr=0):
        return sp.Poly(expr, u, n, t, modulus=p)
    def decoded(rows):
        return sp.Poly.from_dict({(a, b, 0): value for a, b, value in rows},
                                 (u, n, t), modulus=p)
    pivots = list(map(decoded, payload['pivots']))
    x_shift, x_scale, w_shift, w_slope, a_slope = pivots
    coordinates = [poly(1), x_shift + (poly(c) + x_scale) * poly(t),
                   poly(-1) + w_shift + w_slope * poly(t), poly(t),
                   poly(u) + a_slope * poly(t), poly(e + n * t)]
    result = poly()
    for powers, coefficient in sp.Poly(F, *zz).terms():
        scalar = int(coefficient.p) * pow(int(coefficient.q), -1, p) % p
        term = poly(scalar)
        for coordinate, power in zip(coordinates, powers):
            if power:
                term *= coordinate**power
        result += term
    actual = [{} for _ in range(7)]
    for (a, b, j), value in result.terms():
        if a + b <= degree and int(value) % p:
            actual[j][(a, b)] = int(value) % p
    assert all(not actual[j] for j in payload['pivot_rows'])
    for j in [3, 4]:
        expected = {(a, b): value for a, b, value in payload[f'remaining_equation_T{j}']}
        assert actual[j] == expected
    generators = [decoded(payload[f'remaining_equation_T{j}']) for j in [3, 4]]
    witness = payload['nilpotence_witness']
    for identity in witness['identities']:
        a, b = identity['target']
        assert a + b == witness['degree']
        residual = -poly(u**a * n**b)
        for which, a, b, value in identity['multipliers']:
            residual += poly(value * u**a * n**b) * generators[which]
        assert all(a + b > witness['degree'] or int(value) % p == 0
                   for (a, b, _), value in residual.terms())
    return {'file': Path(path).name, 'prime': p, 'jet_order': degree,
            'full_polynomial_replay': 'PASS',
            'explicit_nilpotence_identities': len(witness['identities']),
            'nilpotence_degree': witness['degree']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('packets', nargs='+')
    parser.add_argument('--output')
    args = parser.parse_args()
    zz = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    record = yaml.safe_load((ROOT.parents[1] / 'data/cyclic-triple-residual/instance.rec').read_text())
    F = sp.sympify(record['F'], locals=dict(zip(map(str, zz), zz)))
    assert record['q'] == 1 and sp.sympify(record['A']) == zz[0]**3 * zz[3]**3
    result = {'geometry': geometric_identities(F, zz),
              'local_checks': [replay(path, F, zz) for path in args.packets],
              'scope': 'Exact algebraic checks, not a Lean certificate.'}
    if args.output:
        Path(args.output).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
