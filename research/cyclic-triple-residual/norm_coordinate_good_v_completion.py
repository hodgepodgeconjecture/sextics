"""Close the three ends of the good V=0 rational boundary component.

Two exact monomial charts cover xi^2+xi+1=0 and xi=infinity.  The
infinity chart has a free mu_3 presentation near the points in question;
its apparent genus-one parameter curve is a cover, not a new component.
This is an exact characteristic-zero local calculation, not a Lean proof.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_k3_parameter_ends import all_forms
from norm_coordinate_target_residues import candidates, section_values

ROOT = Path(__file__).resolve().parent
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
l, v, s, t, A, B, H, Q, M, N, r, S, T, z = sp.symbols(
    'l v s t A B H Q M N r S T z')
k = sp.Rational(5, 7)
NORMAL = (A, B, H, Q, M, N)
DIVISORS = (3, 3, 3, 6, 9, 12)


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = F.subs(w, 0)
    beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    line = [(l, l**2*v**3*t), (l**11*v**9*H, r+l**12*v**12*Q),
            (0, 1), (l**5*v**3*B, l**6*v**3*A), (1, 0)]
    uc = (s*v, l**7*v*M, l**8*v**4*N)
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    root = incidence.coeff_monomial(S**6)
    assert root.subs(v, 0) == -l**6-1
    assert sp.diff(root, l).subs(v, 0) == -6*l**5
    divided, initial = [], []
    for j, exponent in enumerate(DIVISORS, 1):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)
                          /(l**(6+j)*v**exponent))
        assert not value.as_numer_denom()[1].has(v, s, t)
        divided.append(value)
        num, den = value.subs(v, 0).as_numer_denom()
        initial.append(sp.factor(sp.rem(num, l**6+1, l)/sp.rem(den, l**6+1, l)))
    solved = {A: M**3/(k*r), B: -M**2*(3*s+M/r)/(k*r),
              N: t*M, H: 0, Q: 0}
    relation = M**3+3*r*s*M**2+3*r**2*s**2*M-6*r**2*t
    remaining = [sp.factor(eq.subs(solved, simultaneous=True)) for eq in initial]
    assert sp.expand(remaining[0]-relation/r**2) == 0 and remaining[1:] == [0]*5
    assert sp.expand(relation-((M+r*s)**3-r**3*s**3-6*r**2*t)) == 0
    jac = sp.factor(sp.Matrix(initial).jacobian(NORMAL).det().subs(solved, simultaneous=True))
    assert jac == -8100*M**2*r**10*(M+r*s)**2/49

    # Both charts are transformations of the *full* saved chart, not
    # merely of its initial equations.  Exact equality checks include
    # every line and norm coefficient.
    saved = json.loads((ROOT/'norm-coordinate-good-v-end.json').read_text())
    V = sp.Symbol('V')
    symbols = {str(aa): aa for aa in (l, V, t, A, B, H, Q, M, N, r)}
    old_line = [[sp.sympify(value, locals=symbols) for value in pair]
                for pair in saved['line']]
    old_uc = [sp.sympify(value, locals=symbols) for value in saved['norm_coefficients']]
    charts = [
        ('finite_cube_roots', {s: 1}, t,
         {V: v, A: A/t**3, B: B/t**2, H: H/t**5, Q: Q/t**6,
          M: M/t, N: N/t**2}, 1),
        ('infinity', {t: 1}, s,
         {V: s*v, t: s**-3, A: s**6*A, B: s**3*B,
          H: s**6*H, Q: s**6*Q, M: s**2*M, N: s**2*N}, -3),
    ]
    rows = {}
    for name, specialize, parameter, transform, volume_constant in charts:
        local_line = [[sp.sympify(aa).subs(specialize) for aa in pair] for pair in line]
        local_uc = [aa.subs(specialize) for aa in uc]
        for old, new in zip([aa for pair in old_line for aa in pair]+old_uc,
                            [aa for pair in local_line for aa in pair]+local_uc):
            assert sp.cancel(old.subs(transform, simultaneous=True)-new) == 0
        ambient = [aa for j in (0, 1, 3) for aa in local_line[j]]+local_uc
        volume = sp.factor(sp.Matrix(ambient).jacobian((l, v, parameter)+NORMAL).det())
        assert volume == volume_constant*l**51*v**35
        coefficient = sp.factor(volume/(l**57*v**sum(DIVISORS)))
        assert coefficient == volume_constant/(v*l**6)
        old_orders, k3_orders, bounds = all_forms(local_line, local_uc, (v,), (-1,))
        assert bounds == [(13,), (7,), (8,)]
        values = section_values(local_line, local_uc)
        orders = {key: min(ex[0] for ex, co in sp.Poly(value, v).terms() if co)
                  for key, value in values.items()}
        new_bounds = [-1+sum(power*orders[key] for key, power in row['factors'].items())
                      for row in candidates()]
        assert min(new_bounds) == 2
        rows[name] = {
            'line': [[str(aa) for aa in pair] for pair in local_line],
            'norm_coefficients': list(map(str, local_uc)),
            'old_chart_variables_in_new_coordinates': {str(aa): str(bb) for aa, bb in transform.items()},
            'initial_equations': [str(eq.subs(specialize)) for eq in initial],
            'curve': str(relation.subs(specialize)),
            'normal_jacobian': str(jac.subs(specialize)),
            'ambient_volume': str(volume), 'canonical_before_unit_jacobians': str(coefficient),
            'old_54_family_bounds_before_exchange': bounds,
            'new_18_section_orders': orders, 'new_18_bounds_before_exchange': new_bounds,
            'old_54_family_bounds_after_exchange': [aa[0]-1 for aa in bounds],
            'new_18_bounds_after_exchange': [aa-1 for aa in new_bounds],
        }

    # Finite roots: M = r*(xi-1), t = r*(xi^3-1)/6.
    xi = sp.Symbol('xi')
    assert sp.cancel(relation.subs({s: 1, M: r*(xi-1), t: r*(xi**3-1)/6})) == 0
    endpoint = M**2+3*r*M+3*r**2
    assert sp.expand(relation.subs({s: 1, t: 0})-M*endpoint) == 0
    # r^6=-1, so r is a unit. Both endpoints have M != 0 and M+r != 0.
    assert endpoint.subs(M, 0) == 3*r**2
    assert endpoint.subs(M, -r) == r**2
    assert sp.discriminant(endpoint, M) == -3*r**2
    rows['finite_cube_roots']['endpoint_equation'] = str(endpoint)
    rows['finite_cube_roots']['normal_smoothness'] = (
        'The quadratic has two distinct roots; neither M nor M+r vanishes. '
        'The normal determinant and the l root derivative are units.')

    # Infinity: t_old=s^-3 is a mu_3 presentation. Its three points at
    # s=0 satisfy M^3=6r^2 and are permuted freely by the group.
    inf_curve = relation.subs(t, 1)
    assert inf_curve.subs(s, 0) == M**3-6*r**2
    assert sp.diff(inf_curve, M).subs(s, 0) == 3*M**2
    assert jac.subs(s, 0) == -8100*M**4*r**10/49
    # The coordinate functions and u are invariant under
    # (s,v,M,N) -> (zeta*s,zeta^-1*v,zeta*M,zeta*N), zeta^3=1.
    weights = {s: 1, v: -1, M: 1, N: 1}
    for value in [aa for pair in line for aa in pair]+list(uc):
        for ex, co in sp.Poly(sp.sympify(value).subs(t, 1), s, v, M, N).terms():
            if co:
                assert sum(ex[j]*weights[aa] for j, aa in enumerate((s, v, M, N))) % 3 == 0
    for ex, co in sp.Poly(inf_curve, s, M).terms():
        if co: assert sum(ex) % 3 == 0
    # The rational parameter on the quotient is xi=(M+rs)/(rs).
    assert sp.cancel((r*((M+r*s)**3-(r*s)**3)-6*(r*s)**3/s**3)
                     -r*inf_curve) == 0
    rows['infinity']['points_above_end'] = 's=0, M^3=6r^2 (three distinct points)'
    rows['infinity']['quotient_parameter'] = 'xi=(M+r*s)/(r*s)'
    rows['infinity']['descent'] = (
        'mu_3 acts by (s,v,M,N)->(zeta*s,zeta^-1*v,zeta*M,zeta*N), '
        'fixing l,A,B,H,Q,r. The action is free near these three points '
        'because M is a unit. The quotient is smooth there and has one '
        'end. Do not count the cubic parameter cover as a new elliptic '
        'base or as a new positive-pg component.')

    # The ordinary blowup is valid in both charts, including all its
    # projective directions: its homogeneous tangent is a smooth cubic
    # whenever M is a unit.
    R, Z, U, q = sp.symbols('R Z U q')
    exchange = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
    assert all(sum(ex) >= 3 for ex, co in sp.Poly(exchange, v, S, z).terms() if co)
    first = sp.cancel(exchange.subs({S: v*R, z: v*Z}, simultaneous=True)/v**3)
    assert not first.as_numer_denom()[1].has(v, s, t, R, Z)
    cubic = sp.factor(sp.rem(sp.expand(first.subs(v, 0)), l**6+1, l)
                      .subs(A, M**3/(k*r)))
    expected = Z**3+k*(l*R)**3+3*M*(l*R)*Z-M**3
    assert sp.expand(cubic-expected) == 0
    homogeneous = Z**3+k*U**3+3*M*U*Z*q-M**3*q**3
    constant = Z**3+k*U**3+3*U*Z-1
    assert sp.expand(homogeneous.subs({Z: M*Z, U: M*U, q: 1}, simultaneous=True)
                     /M**3-constant) == 0
    critical = sp.expand(constant.subs(U, -Z**2))
    assert sp.rem(critical, Z**3+1/k, Z) == (1-k)/k
    assert constant.subs({U: 0, Z: 0}) == -1
    assert sp.diff(homogeneous, q).subs(q, 0) == 3*M*U*Z
    assert k != 0 and (1-k)/k != 0
    assert 1+1+1-1-3 == -1
    return {
        'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'full_two_parameter_initial_equations': list(map(str, initial)),
        'normal_solution': {str(aa): str(bb) for aa, bb in solved.items()},
        'normal_curve': str(relation), 'normal_jacobian': str(jac),
        'incidence_divisors_l_v': [[6+j, ee] for j, ee in enumerate(DIVISORS, 1)],
        'root_derivative_at_v_zero': '-6*l^5; a unit since l^6=-1',
        'charts': rows, 'exchange_tangent_cubic': str(homogeneous),
        'exchange_discrepancy': -1,
        'exchange_smoothness': 'M and k are units. Scaling U,Z by M gives the previously checked fixed smooth cubic; the affine critical values are -1 and (1-k)/k, and infinity is smooth.',
        'completion': 'The two roots of xi^2+xi+1 and xi=infinity are covered. Together with norm_coordinate_good_v_end.py, this closes every point of this rational component. No new exceptional surface or residue block occurs at its three ends.',
        'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in ('norm-coordinate-good-v-end.json', 'norm_coordinate_good_v_end.py',
                                      'norm_k3_parameter_ends.py', 'norm_coordinate_target_residues.py')},
        'checks': 'PASS: full polynomial divisions, exact overlap maps, both unit normal Jacobians, all projective exchange directions, free quotient descent, and all 72 form bounds.',
        'scope': 'Completes only the good Hc=+2,V=0 rational component. The bad Hc=-2 branch, coordinate-line infinity, other old endpoints, global component completeness, target Gysin, and Lean certificate remain open.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
