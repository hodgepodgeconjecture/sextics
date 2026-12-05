"""Audit the eighteen K3 numerators on the previously controlled special charts.

Exact numerator valuations reuse the saved normalizations and canonical
orders. Their stated endpoint exclusions persist. The only logarithmic
pole produced here is the intended K3 residue divisor in the mu9 chart.
This is not a complete global pole audit or a Lean certificate.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT = Path(__file__).resolve().parent
SYMS = {name: sp.Symbol(name) for name in
        'X0 X1 X2 Y0 Y1 Y2 s h p l t tau A B z V V0 W r S T E G H Q U M N P D n'.split()}
globals().update(SYMS)


def parse(value):
    return sp.sympify(value, locals=SYMS)


def chart(name, line, uc, variables, canonical, note):
    pl = lambda i, j: sp.expand(line[i][0]*line[j][1]-line[i][1]*line[j][0])
    values = {'a': pl(0, 2), 'e': pl(0, 4), 'b': pl(1, 4),
              'p0': pl(2, 4), 'U2': section_values(line, uc)['U2']}
    orders = {}
    for key, value in values.items():
        terms = sp.Poly(value, *variables).terms()
        assert any(co for ex, co in terms)
        orders[key] = tuple(min(ex[j] for ex, co in terms if co)
                            for j in range(len(variables)))
    rows = []
    for i in range(6):
        for j in range(3):
            padding = 10-i-2*j
            assert padding >= 0 and 1+3+i+2*j+padding == 14
            rows.append(tuple(orders['a'][v]+3*orders['e'][v]+i*orders['b'][v]
                              + j*orders['U2'][v]+padding*orders['p0'][v]+canonical[v]
                              for v in range(len(variables))))
    minima = tuple(min(row[v] for row in rows) for v in range(len(variables)))
    assert min(minima) >= 0
    return {'chart': name, 'variables': list(map(str, variables)),
            'section_orders': orders, 'canonical_coefficient_orders': canonical,
            'new_18_coefficient_lower_bounds': minima,
            'resolution_and_scope': note}


def main():
    target = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(target.read_text())
    F = parse(rec['F']); C = F.subs(X2, 0)
    assert rec['q'] == 1 and parse(rec['A']) == X0**3*Y0**3
    target_hash = hashlib.sha256(target.read_bytes()).hexdigest()
    dependencies = {}

    def read(name):
        data = json.loads((ROOT/name).read_text())
        assert data['protected_target_sha256'] == target_hash
        dependencies[name] = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        return data

    tails = read('norm-rational-tail-charts.json')
    elliptic = read('norm-elliptic-tail-covers.json')
    last = read('norm-remaining-r3-ends.json')
    read('norm-finite-pole-toric.json')
    read('norm-xy-zero-charts.json')
    read('norm-xy-exception-curve.json')
    read('norm-boundary-zero-endpoint.json')
    read('norm-remaining-cancellations.json')
    result = []
    for key in ('old_E_infinity', 'old_E_zero_bridge', 'next_infinity_bridge',
                'next_finite_pole_bridge', 'genus_four_return_bridge'):
        item = tails[key]
        line = [[parse(v) for v in pair] for pair in item['line']]
        uc = [parse(v) for v in item['norm_coefficients']]
        coefficient = parse(item['canonical_coefficient'])
        toric = key != 'old_E_infinity'
        if toric:
            mapping = {s: A*B, p: B**3}
            line = [[sp.expand(v.subs(mapping)) for v in pair] for pair in line]
            uc = [sp.expand(v.subs(mapping)) for v in uc]
            coefficient = sp.factor(coefficient.subs(mapping))
        variables = (A, B) if toric else (s,)
        canonical = tuple(int(coefficient.as_powers_dict().get(v, 0)) for v in variables)
        result.append(chart(key, line, uc, variables, canonical,
                            'Prior crepant cubic/A2 resolution; its unit-normal-Jacobian and parameter exclusions are unchanged.'))

    line = [(s**5*tau*E, s**10*tau**2*n*G),
            (s**31*tau**5*n**3*H, r+s**39*tau**6*n**3*Q),
            (0, 1), (s, s**9*tau), (1, 0)]
    uc = (V+s**39*tau**6*n**3*U, s**8*tau*M, s**13*tau**2*n)
    mapping = {s: A*B, n: B**3}
    line = [[sp.sympify(v).subs(mapping) for v in pair] for pair in line]
    uc = [v.subs(mapping) for v in uc]
    result.append(chart('first_finite_pole_mu3', line, uc, (A, B), (-23, -29),
                        'Prior crepant ordinary cubic blowup and A2 charts; tau is a unit at this crossing.'))

    for key in ('R3_t_minus_half', 'R2_infinity_and_extra_branch'):
        item = elliptic[key]
        line = [[parse(v) for v in pair] for pair in item['line']]
        uc = [parse(v) for v in item['norm_coefficients']]
        row = chart(key, line, uc, (A, B), (-12, -11),
                    'At finite B nonzero the elliptic-cone discrepancy is -1. At the origin the first weighted discrepancy is zero and the remaining cone discrepancy is -1. q=infinity remains excluded.')
        aa, bb = row['new_18_coefficient_lower_bounds']
        assert aa >= 1 and bb >= 1
        row['finite_B_after_cone_blowup'] = aa-1
        row['at_origin_first_exceptional_lower_bound'] = 2*aa+2*bb
        result.append(row)

    item = last['R3_t_zero']
    line = [[parse(v) for v in pair] for pair in item['line']]
    lm = dict(zip((X0, X1, Y0, Y1, Y2), (aa*S+bb*T for aa, bb in line)))
    c1 = sp.Poly(sp.expand(C.subs(lm)), S, T).coeff_monomial(S**5*T)
    uc = (V, c1/(3*V**2), l**7*N)
    result.append(chart('R3_t_zero', line, uc, (l,), (-11,),
                        'Prior crepant ordinary cubic blowup and exact A2 chart.'))

    item = last['R3_quadratic_ends']
    line = [[parse(v) for v in pair] for pair in item['line']]
    uc = [parse(v) for v in item['norm_coefficients']]
    row = chart('R3_quadratic_ends', line, uc, (A, B), (-11, -6),
                'First weights (1,1,3,3), discrepancy -2; A chart then weights (1,2,2), discrepancy -2. The second exceptional divisor is the intended K3 logarithmic pole. The other chart is A2.')
    aa, bb = row['new_18_coefficient_lower_bounds']
    assert (aa, bb) == (3, 1)
    assert aa+bb-2 == 2 and bb-2 == -1
    row['after_two_blowups_q_f_orders'] = [aa+bb-2, bb-2]
    row['quotient_descent'] = ('The invariant form is holomorphic off f=0 and logarithmic there. '
                               'Its monomial top-form exponents are positive in every other coordinate; '
                               'the quotient lattice pairs positively with every new ray. Thus quotient '
                               'resolution adds no other polar divisor.')
    result.append(row)

    line = [(s**5*tau*E, s**13*tau**2*G),
            (s**40*tau**5*H, r+s**48*tau**6*Q),
            (0, 1), (s, s**9*tau), (1, 0)]
    uc = (V+s**48*tau**6*U, s**8*tau*M, s**16*tau**2*N)
    result.append(chart('X1_Y0_zero_and_finite_genus4', line, uc, (s, tau), (-29, -4),
                        'Prior smooth curve normalization and uniform A2 exchange. Only the already controlled finite affine points and zero crossings are included.'))

    line = [(s*t**2*E, s**2*t**3*G), (s*t**5*P, r+t**6*Q),
            (s, t), (1, 0), (0, 1)]
    uc = (V+s**5*t**11*U, s**2*t*M, s*t**2*N)
    ambient = [aa for j in (0, 1, 2) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((s, t, E, G, P, Q, U, M, N)).det())
    divisions = ((5, 11), (2, 1), (1, 2), (2, 3), (2, 4), (1, 5), (0, 6))
    coefficient = sp.factor(volume/(s**sum(v[0] for v in divisions)*t**sum(v[1] for v in divisions)))
    canonical = tuple(int(coefficient.as_powers_dict().get(v, 0)) for v in (s, t))
    result.append(chart('genus34_zero', line, uc, (s, t), canonical,
                        'Prior unit normal Jacobian and A2 exchange at the six s=0 preimages per r.'))
    return {'protected_target_sha256': target_hash, 'dependencies': dependencies,
            'charts': result, 'chart_count': len(result),
            'checks': 'PASS: exact valuations of all eighteen global L14 numerators on twelve previously controlled special chart types; only the intended K3 logarithmic pole occurs after the stated resolutions.',
            'scope': 'This extends the local audit to the new eighteen forms. Every exclusion in the referenced normalizations persists. No global logarithmic-form theorem, nonextension theorem, target Gysin result, or Lean certificate follows.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
