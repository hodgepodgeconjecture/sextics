"""Exact local completion of the three remaining K3 parameter ends.

Two smooth parameter charts and one new rational-component crossing
have unit normal Jacobians. Weighted exchange resolutions control all
fifty-four forms, with only the intended K3 logarithmic pole for the
new eighteen. A fourth chart closes the new rational component's infinity.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT = Path(__file__).resolve().parent
k = sp.Rational(5, 7)
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
l, h, E, t, H, Q, M, N, V, r, S, T, z, c, Z = sp.symbols(
    'l h E t H Q M N V r S T z c Z')
VARIABLES = (E, t, H, Q, M, N)


def valuation(value, variables):
    terms = sp.Poly(value, *variables).terms()
    assert any(co for ex, co in terms)
    return tuple(min(ex[j] for ex, co in terms if co) for j in range(len(variables)))


def all_forms(line, uc, variables, canonical):
    values = section_values(line, uc)
    orders = {key: valuation(value, variables) for key, value in values.items()}
    families = []
    for family in (0, 1):
        rows = []
        for i in range(6):
            for j in range(3):
                ip = 6 if (i, j) == (0, 0) else i
                padding = (10 if family == 0 else 11)-ip-2*j
                factors = ((1, 'Hay' if family == 0 else 'HXy'),
                           (2 if family == 0 else 1, 'c0'),
                           (ip, 'd'), (j, 'U0'), (padding, 'p0'))
                rows.append(tuple(sum(power*orders[key][v] for power, key in factors)+canonical[v]
                                  for v in range(len(variables))))
        families.append(tuple(min(row[v] for row in rows) for v in range(len(variables))))
    pl = lambda i, j: sp.expand(line[i][0]*line[j][1]-line[i][1]*line[j][0])
    new_values = {'a': pl(0, 2), 'e': pl(0, 4), 'b': pl(1, 4),
                  'p0': values['p0'], 'U2': values['U2']}
    new_orders = {key: valuation(value, variables) for key, value in new_values.items()}
    rows = []
    for i in range(6):
        for j in range(3):
            padding = 10-i-2*j
            assert padding >= 0 and 1+3+i+2*j+padding == 14
            rows.append(tuple(new_orders['a'][v]+3*new_orders['e'][v]+i*new_orders['b'][v]
                              +j*new_orders['U2'][v]+padding*new_orders['p0'][v]+canonical[v]
                              for v in range(len(variables))))
    families.append(tuple(min(row[v] for row in rows) for v in range(len(variables))))
    return orders, new_orders, families


def exchange_resolution(beta, lm, uc, center, two_steps, ordinary=False):
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    equation = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1))
    # Usually weights (1,2,2), discrepancy -2. At the new tail's
    # infinity use ordinary weights (1,1,1), discrepancy -1.
    weight = 1 if ordinary else 2
    first = sp.cancel(equation.subs({S: l**weight*c, z: l**weight*Z}, simultaneous=True)/l**(3*weight))
    assert not first.as_numer_denom()[1].has(l, h, c, Z)
    if two_steps:
        # In the l chart the only remaining exceptional singularity
        # is c=Z=h=0. Blow it up ordinarily, with discrepancy -1.
        second = sp.cancel(first.subs({c: h*c, Z: h*Z}, simultaneous=True)/h**3)
        assert not second.as_numer_denom()[1].has(l, h, c, Z)
        exceptional = sp.factor(second.subs({l: 0, h: 0}).subs(center, simultaneous=True))
    else:
        exceptional = sp.factor(first.subs({l: 0, h: 0}).subs(center, simultaneous=True))
    constant = sp.factor(exceptional-Z**3+3*V*c**2*Z)
    assert not constant.has(c, Z) and constant != 0
    # The projective cubic Z^3-3V*c^2*Z+constant*q^3 is smooth:
    # its q derivative forces q=0, where the three points are simple.
    q = sp.Symbol('q')
    cubic = Z**3-3*V*c**2*Z+constant*q**3
    assert sp.diff(cubic, q) == 3*constant*q**2
    assert sp.discriminant(cubic.subs({q: 0, c: 1}), Z) == 108*V**3
    # At h=0 the first weighted exceptional cubic has three distinct
    # branches, whose only meeting point is the l chart's c=Z=0.
    # Its other charts therefore introduce only finite quotient issues.
    assert (1+2+2)-1-6 == -2
    assert (1+1+1)-1-3 == -1
    return {'first_weights': [1, weight, weight], 'first_discrepancy': -weight,
            'second_weights': [1, 1, 1] if two_steps else None,
            'second_discrepancy': -1 if two_steps else None,
            'last_exceptional_affine_cubic': str(exceptional),
            'nonzero_cubic_constant': str(constant),
            'smoothness': 'The projective cubic is smooth because V and its constant are units. The other first-blowup charts are smooth on their finite covers.',
            'descent': 'Finite abelian quotient charts; invariant top forms are regular, or logarithmic only along the strict K3 divisor. Positive monomial exponents in all other coordinates exclude new polar rays.'}


def make_chart(C, beta, name, line, uc, divisors, center, expected_jac, scope, coordinate_map):
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    cc = sp.Poly(sp.expand(C.subs(lm)), S, T)
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    divided = []
    for j, (ll, hh) in enumerate(divisors, 1):
        coefficient = incidence.coeff_monomial(S**(6-j)*T**j)
        quotient = sp.cancel(coefficient/l**ll/h**hh)
        assert not quotient.as_numer_denom()[1].has(l, h)
        divided.append(quotient)
    initial = [sp.factor(value.subs({l: 0, h: 0})) for value in divided]
    assert all(sp.cancel(value.subs(center, simultaneous=True)) == 0 for value in initial)
    jac = sp.factor(sp.Matrix(initial).jacobian(VARIABLES).det().subs(center, simultaneous=True))
    assert jac == expected_jac
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc[1:])
    volume = sp.factor(sp.Matrix(ambient).jacobian((l, h)+VARIABLES).det())
    coefficient = sp.factor(volume/(3*V**2*l**sum(v[0] for v in divisors)*h**sum(v[1] for v in divisors)))
    two_steps = name in ('t_minus_three', 't_minus_two_thirds')
    ordinary = name == 'new_component_infinity'
    variables = (l, h) if two_steps else (l,)
    canonical = tuple(int(coefficient.as_powers_dict().get(v, 0)) for v in variables)
    old_orders, new_orders, bounds = all_forms(line, uc, variables, canonical)
    decrements = (-2, -1) if two_steps else ((-1,) if ordinary else (-2,))
    final_bounds = [tuple(a+b for a, b in zip(row, decrements)) for row in bounds]
    assert all(min(row) >= 0 for row in final_bounds[:2])
    assert final_bounds[2] == ((-1, 0) if two_steps else ((0,) if ordinary else (-1,)))
    result = {'line': [[str(aa), str(bb)] for aa, bb in line],
              'norm_coefficients': list(map(str, uc)),
              'root_equation': str(V**3-cc.coeff_monomial(S**6)),
              'incidence_divisors_l_h': divisors,
              'initial_equations': list(map(str, initial)),
              'center': {str(key): str(value) for key, value in center.items()},
              'normal_jacobian': str(jac), 'ambient_volume': str(volume),
              'canonical_coefficient_before_unit_normal_jacobian': str(coefficient),
              'old_section_orders': old_orders, 'new_section_orders': new_orders,
              'all_three_family_bounds_before_exchange': bounds,
              'all_three_family_bounds_after_exchange': final_bounds,
              'exchange_resolution': exchange_resolution(beta, lm, uc, center, two_steps, ordinary),
              'coordinate_map_from_old_K3_chart': coordinate_map, 'scope': scope}
    if name == 't_minus_two_thirds':
        # The new component h=0 is smooth at every finite l, not
        # merely at its crossing l=0 with the old K3 component.
        assert all(sp.expand(value.subs(h, 0)-value.subs({l: 0, h: 0})) == 0 for value in divided)
        assert cc.coeff_monomial(S**6).subs(h, 0) == 1
        # At any l!=0 the ordinary (h,S,z) cone has this smooth cubic.
        q = sp.Symbol('q')
        raw = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1))
        scaled = sp.Poly(sp.expand(raw.subs({h: q*h, S: q*S, z: q*z}, simultaneous=True)), q)
        tangent = scaled.nth(3)
        assert sp.expand(tangent-(z**3-3*V*S**2*z+k*l**6*h**3)) == 0
        assert scaled.nth(0) == scaled.nth(1) == scaled.nth(2) == 0
        result['new_rational_component'] = {'parameter': 'l at h=0',
                                             'normal_jacobian': str(jac),
                                             'finite_nonzero_l_exchange_tangent': str(tangent),
                                             'status': 'All finite l controlled here; the separate new_component_infinity chart closes its last point.'}
    return result


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text()); F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    beta = k*(X**3+X*a*b+x*y*a); C = F.subs(w, 0)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    records = {}
    line = [(l, l**2*h), (l**11*h**5*H, r+l**12*h**6*Q),
            (0, 1), (l**5*h**2*E*t, l**6*h**3*E), (1, 0)]
    uc = (V, l**7*h*M, l**8*h**2*N)
    center = {E: 7/(2*r), t: -3, H: -1/r**5, Q: -7/(12*r**5),
              M: 2/V**2, N: 5/(2*V**2)}
    records['t_minus_three'] = make_chart(C, beta, 't_minus_three', line, uc,
        [(6+j, j) for j in range(1, 7)], center, -24300*V**4*r**11/7,
        'Closes t_old=-3 on the K3 component l=0. No new norm-parameter component is introduced. The h=0 branch continues toward a coordinate-line locus, whose remote points are not covered by this local result.',
        'l=l_old, h=d_old, E=e_old/h^2, t=t_old. The other normal coordinates are rescaled by their displayed monomials.')

    line = [(h*l, h*l**2), (h**6*l**11*H, r+h**6*l**12*Q),
            (0, 1), (h**4*l**5*E*t, h**4*l**6*E), (1, 0)]
    uc = (V, h**6*l**7*M, h**6*l**8*N)
    center = {E: -21, t: -sp.Rational(2, 3), H: -1/r**5, Q: -1/(6*r**5),
              M: 16/(3*V**2), N: 20/(3*V**2)}
    records['t_minus_two_thirds'] = make_chart(C, beta, 't_minus_two_thirds', line, uc,
        [(6+j, 6) for j in range(1, 7)], center, 24300*V**4*r**10/7,
        'Closes t_old=-2/3 on l=0 and the crossing with h=0. The latter is an additional rational component, controlled for every finite l.',
        'h=1/d_old, l=l_old*d_old, E=e_old/d_old, t=t_old. Thus l_old=h*l.')

    line = [(l, l**2*t), (l**11*H, r+l**12*Q),
            (0, 1), (l**5*E, l**6*h*E*t), (1, 0)]
    uc = (V, l**7*M, l**8*N)
    center = {E: -7*r, t: r, H: -sp.Rational(1, 6), Q: -r/6,
              M: r/(3*V**2), N: 0}
    records['t_infinity'] = make_chart(C, beta, 't_infinity', line, uc,
        [(6+j, 0) for j in range(1, 7)], center, 24300*V**4*r**15/7,
        'Closes t_old=infinity on l=0 without a new norm-parameter component. The solution with d_old approaching r is selected; other solutions of the initial equations are not asserted to be classified.',
        'h=1/t_old, l=l_old, E=e_old*t_old, t=d_old; H=e_old*H_old and Q=e_old*Q_old.')

    line = [(l*h, l), (l**6*h*H, r+l**6*Q),
            (0, 1), (l**4*h**3*E*t, l**4*h**2*E), (1, 0)]
    uc = (V, l**6*h**5*M, l**6*h**4*N)
    center = {E: -21, t: -sp.Rational(2, 3), H: -1/r**5, Q: -1/(6*r**5),
              M: 16/(3*V**2), N: 20/(3*V**2)}
    records['new_component_infinity'] = make_chart(C, beta, 'new_component_infinity', line, uc,
        [(6, 6-j) for j in range(1, 7)], center, 24300*V**4*r**10/7,
        'Closes the new rational component at infinity without another parameter component. All 54 forms are regular here. The h=0 coordinate-line branch away from this neighborhood remains unaudited.',
        'Writing (L,Hbase) for (l,h) in the t_minus_two_thirds chart, h=1/L and l=Hbase*L^2. Thus L=1/h and Hbase=l*h^2; the six normal coordinates are unchanged.')

    # Identify the three centers from the exact previously found
    # rational parameterization, rather than selecting unrelated roots.
    old_t = sp.Symbol('old_t'); R = 3*old_t**2+6*old_t+5
    old_d = 3*r*(old_t+3)/(3*old_t+2)
    old_e = -45*r*(old_t+3)**2/(k*(3*old_t+2)*R)
    previous_path = ROOT/'norm-remaining-r3-ends.json'
    previous = json.loads(previous_path.read_text())
    target_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    assert previous['protected_target_sha256'] == target_hash
    previous_component = previous['new_rational_component']['component']
    assert sp.cancel(sp.sympify(previous_component['d']).subs(t, old_t)-old_d) == 0
    assert sp.cancel(sp.sympify(previous_component['e']).subs(t, old_t)-old_e) == 0
    assert sp.limit(old_e/old_d**2, old_t, -3) == 7/(2*r)
    assert sp.limit(old_e/old_d, old_t, -sp.Rational(2, 3)) == -21
    assert sp.limit(old_t*old_e, old_t, sp.oo) == -7*r
    assert sp.limit(old_d, old_t, sp.oo) == r
    return {'protected_target_sha256': target_hash,
            'previous_component_report_sha256': hashlib.sha256(previous_path.read_bytes()).hexdigest(),
            'root_conditions': 'r^6=-1; V^3=C0 exactly, with V^3=1 at each indicated center.',
            'charts': records,
            'checks': 'PASS: exact original-polynomial incidence divisions, four unit normal Jacobians, ambient canonical determinants, full-polynomial weighted exchange charts, and all 54 numerator bounds.',
            'scope': 'All three previously missing K3 parameter ends and the entire added rational component are locally controlled. Combined with earlier charts the entire displayed K3 parameter component is controlled. Remote coordinate-line points and previously listed boundaries remain open. No global pole, nonextension, target Gysin, or Lean certificate theorem is asserted.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
