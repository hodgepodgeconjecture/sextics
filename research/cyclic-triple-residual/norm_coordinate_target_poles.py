"""Audit the new target residue numerators on 34 controlled chart types.

The immutable earlier drivers supply their exact normalizations. Their
excluded endpoints stay excluded. All 18 new forms are regular here
except for logarithmic poles along the intended coordinate-line surface.
This is not a complete global pole or residue exactness theorem.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

import norm_k3_special_poles as prior
import norm_k3_residue_block as prior_generic
from norm_coordinate_target_residues import candidates, section_values

ROOT = Path(__file__).resolve().parent
SYMS = {name: sp.Symbol(name) for name in
        's h p l t tau epsilon A B z V V0 W r S T E G H Q U M N P D n L e q'.split()}


def parse(value):
    return sp.sympify(value, locals=SYMS)


def audit(name, line, uc, variables, canonical, note):
    values = section_values(line, uc)
    orders = {}
    for key, value in values.items():
        num, den = sp.cancel(value).as_numer_denom()
        pn, pd = sp.Poly(num, *variables), sp.Poly(den, *variables)
        assert num != 0
        orders[key] = tuple(min(ex[j] for ex, co in pn.terms() if co)
                            -min(ex[j] for ex, co in pd.terms() if co)
                            for j in range(len(variables)))
    rows = [tuple(int(canonical[j])+sum(power*orders[key][j] for key, power in row['factors'].items())
                  for j in range(len(variables))) for row in candidates()]
    minima = tuple(min(row[j] for row in rows) for j in range(len(variables)))
    assert min(minima) >= 0
    return {'chart': name, 'variables': list(map(str, variables)), 'canonical_orders': list(canonical),
            'section_orders': orders, '18_individual_coefficient_bounds': rows,
            'coefficient_minima': minima, 'prior_resolution_and_scope': note}


def main():
    rows = []
    # Capture the twelve actual chart inputs of the unchanged previous
    # driver. Its own K3-form assertions still run independently; the
    # new sections are evaluated by audit above, with separate checks.
    original_chart = prior.chart

    def capture(name, line, uc, variables, canonical, note):
        old_result = original_chart(name, line, uc, variables, canonical, note)
        row = audit(name, line, uc, variables, canonical, note)
        aa = row['coefficient_minima'][0]
        if name in ('R3_t_minus_half', 'R2_infinity_and_extra_branch'):
            bb = row['coefficient_minima'][1]
            assert aa >= 1 and bb >= 1
            row['new_forms_after_exchange'] = {'finite_B': aa-1, 'first_exceptional': 2*aa+2*bb,
                                               'remaining_cone': min(aa, bb)-1}
        elif name == 'R3_quadratic_ends':
            bb = row['coefficient_minima'][1]
            assert aa+bb-2 >= 0 and bb-2 >= 0
            row['new_forms_after_exchange'] = [aa+bb-2, bb-2]
        else:
            row['new_forms_after_exchange'] = 'Prior exchange resolution is crepant; all displayed bounds are nonnegative.'
        row['new_poles'] = 'none'
        rows.append(row)
        return old_result

    prior.chart = capture
    try:
        old_report = prior.main()
    finally:
        prior.chart = original_chart
    assert len(rows) == 12
    target_hash = old_report['protected_target_sha256']
    dependencies = dict(old_report['dependencies'])

    def read(name):
        path = ROOT/name
        data = json.loads(path.read_text())
        assert data['protected_target_sha256'] == target_hash
        dependencies[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        return data

    def from_saved(name, item, variables, canonical, note):
        line = [[parse(value) for value in pair] for pair in item['line']]
        uc = [parse(value) for value in item['norm_coefficients']]
        return audit(name, line, uc, tuple(SYMS[v] for v in variables.split()), canonical, note)

    item = read('norm-remaining-r3-ends.json')['new_rational_component']
    row = from_saved('new_K3_parameter_component', item, 'l', (-6,),
                     'Generic point only. Weighted (1,2,2) exchange blowup has discrepancy -2.')
    assert row['coefficient_minima'] == (4,)
    row.update({'new_forms_after_exchange': [2], 'new_poles': 'none'})
    rows.append(row)

    data = read('norm-k3-parameter-ends.json')['charts']
    for name, canonical, first, second in (
        ('t_minus_three', (-6, -2), 2, 1), ('t_minus_two_thirds', (-6, -3), 2, 1),
        ('t_infinity', (-6, 0), 2, 0), ('new_component_infinity', (-3, 0), 1, 0)):
        row = from_saved(name, data[name], 'l h', canonical,
                         'Use the exact weighted/cone resolution and exclusions in norm-k3-parameter-ends.json.')
        aa, bb = row['coefficient_minima']
        after = [aa-first, bb-second]
        assert after[0] >= 0 and after[1] >= (-1 if name == 't_minus_three' else 0)
        row.update({'new_forms_after_exchange': after,
                    'new_poles': 'logarithmic along the coordinate-line surface at l=0,Hc=+3'
                    if name == 't_minus_three' else 'none'})
        rows.append(row)

    data = read('norm-genus4-projective-ends.json')
    row = from_saved('genus4_four_lambda_zero_points', data['four_lambda_zero_points'], 's', (-29,),
                     'The four centers have unit normal Jacobians and crepant A2 exchange resolutions.')
    row.update({'new_forms_after_exchange': list(row['coefficient_minima']), 'new_poles': 'none'})
    rows.append(row)
    last = data['last_lambda_infinity_point']
    row = from_saved('genus4_last_lambda_infinity_point', last, 'h L', (-18, -29),
                     'Crepant ordinary cubic blowup followed by A2 charts.')
    row.update({'new_forms_after_exchange': list(row['coefficient_minima']), 'new_poles': 'none'})
    rows.append(row)
    row = from_saved('genus4_tail_infinity', last['tail_infinity'], 'epsilon p', (-18, -24),
                     'Weights (2,1,2,2), discrepancy zero, then an ordinary cone of discrepancy -1.')
    aa, bb = row['coefficient_minima']
    assert 2*aa+bb >= 0 and bb-1 >= 0
    row.update({'new_forms_after_exchange': [2*aa+bb, bb-1], 'new_poles': 'none'})
    rows.append(row)

    data = read('norm-genus4-tail-closure.json')
    for name, variables, canonical, allowed in (
        ('epsilon_infinity', 'q A', (-7, -24), False),
        ('final_rational_component_infinity', 'e p', (-7, -2), True)):
        row = from_saved(name, data[name], variables, canonical,
                         'Weights (2,1,2,2), discrepancy zero, then a smooth cubic cone of discrepancy -1; other chart is A2.')
        aa, bb = row['coefficient_minima']
        after = [2*aa+bb, bb-1]
        assert after[0] >= 0 and after[1] >= (-1 if allowed else 0)
        row.update({'new_forms_after_exchange': after,
                    'new_poles': 'logarithmic along the coordinate-line surface at l=0,Hc=-3'
                    if allowed else 'none'})
        rows.append(row)
    assert len(rows) == 22
    # Reuse the eleven generic normalizations of the unchanged K3
    # driver, retaining its previous assertions and all exclusions.
    captured = []
    original_values = prior_generic.section_values

    def capture_generic(line, uc):
        captured.append((line, uc))
        return original_values(line, uc)

    prior_generic.section_values = capture_generic
    try:
        generic_report = prior_generic.generic_audit(target_hash)
    finally:
        prior_generic.section_values = original_values
    assert len(captured) == len(generic_report['charts']) == 11
    dependencies.update(generic_report['dependencies'])
    for item, (line, uc) in zip(generic_report['charts'], captured):
        row = audit('generic_'+item['chart'], line, uc, (sp.Symbol('epsilon'),),
                    (item['canonical_order'],), generic_report['scope'])
        row.update({'new_forms_after_exchange': list(row['coefficient_minima']), 'new_poles': 'none'})
        rows.append(row)
    eps, EE, GG, PP, QQ, BB, UU, MM, NN, VV, rr = sp.symbols('epsilon E0 G0 P0 Q0 B0 U0 M0 N0 V r')
    line = [(eps**4*EE, eps**9*GG), (eps**25*PP, rr+eps**30*QQ),
            (1, 0), (eps**2, eps**7*BB), (0, 1)]
    uc = (VV+eps**24*UU, eps**14*MM, eps**10*NN)
    read('norm-boundary-infinity-surface.json')
    row = audit('old_pg2_exceptional_surface', line, uc, (eps,), (-17,),
                'Generic pg=2 surface: the canonical order includes the relative elliptic correction -3. Special E-values retain the earlier exclusions.')
    assert row['coefficient_minima'][0] >= 0
    row.update({'new_forms_after_exchange': list(row['coefficient_minima']), 'new_poles': 'none'})
    rows.append(row)
    assert len(rows) == 34
    for name in ('norm_k3_special_poles.py', 'norm_coordinate_target_residues.py',
                 'norm_boundary_residue_poles.py', 'norm_k3_residue_block.py'):
        dependencies[name] = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
    return {'protected_target_sha256': target_hash, 'dependencies': dependencies,
            'charts': rows, 'chart_count': len(rows),
            'toric_warning': 'The four rational bridges use hp=s^3 and the cover s=A*B,p=B^3. Treating s,p as independent produces spurious negative p-orders. This audit uses the actual toric coordinates.',
            'descent': 'All numerators are global sections, so the forms are invariant under the finite chart deck groups. Positive monomial top-form exponents in other coordinates give regular quotient descent; exponent zero is allowed only along the intended logarithmic divisor.',
            'checks': 'PASS: all 18 target numerators on 34 previously controlled chart types; no new polar divisor beyond the intended coordinate-line surface.',
            'scope': 'Preserves every excluded point and boundary family in the prior sources. This is not an exhaustive global pole theorem, global residue-surjectivity result, target Gysin calculation, or Lean certificate.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
