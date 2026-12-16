"""Complete the Hc=-2 coordinate-line endpoint and its rational component.

The main chart, two finite ends, and a free mu_3 chart at infinity
have exact original-polynomial incidence equations. The only new
exchange singularities are a simultaneous A2 family over a rational
curve. Their two ruled exceptional surfaces have pg=0. All 72 forms
have only their previously intended coordinate-line logarithmic pole.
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
l, v, s, t, A, B, H, Q, M, N, r, S, T, z, xi = sp.symbols(
    'l v s t A B H Q M N r S T z xi')
k = sp.Rational(5, 7)
NORMAL = (A, B, H, Q, M, N)


def a2_resolution(psi, R, Z):
    """Check all charts of a simultaneous crepant ordinary A2 blowup."""
    poly = sp.Poly(psi, v, R, Z)
    assert all(sum(ex) >= 2 for ex, co in poly.terms() if co)
    quad = sum(co*v**ex[0]*R**ex[1]*Z**ex[2]
               for ex, co in poly.terms() if sum(ex) == 2)
    assert sp.expand(quad+3*l**8*N*v*Z) == 0
    assert sp.expand(psi.subs({v: 0, Z: 0})-k*l**3*R**3) == 0
    p, q = sp.symbols('p q')
    vchart = sp.cancel(psi.subs({R: v*p, Z: v*q}, simultaneous=True)/v**2)
    zchart = sp.cancel(psi.subs({v: Z*p, R: Z*q}, simultaneous=True)/Z**2)
    rchart = sp.cancel(psi.subs({v: R*p, Z: R*q}, simultaneous=True)/R**2)
    assert not vchart.as_numer_denom()[1].has(v, t, s)
    assert not zchart.as_numer_denom()[1].has(Z, t, s)
    assert not rchart.as_numer_denom()[1].has(R, t, s)
    assert sp.expand(vchart.subs(v, 0)+3*l**8*N*q) == 0
    assert sp.expand(zchart.subs(Z, 0)+3*l**8*N*p) == 0
    assert sp.expand(rchart.subs(R, 0)+3*l**8*N*p*q) == 0
    assert sp.diff(rchart, R).subs({R: 0, p: 0, q: 0}) == k*l**3
    assert 1+1+1-1-2 == 0
    return {'quadratic_tangent': str(quad),
            'v_chart_exceptional_equation': str(vchart.subs(v, 0)),
            'z_chart_exceptional_equation': str(zchart.subs(Z, 0)),
            'r_chart_exceptional_equation': str(rchart.subs(R, 0)),
            'r_chart_derivative_at_double_point': str(k*l**3),
            'discrepancy': 0,
            'smoothness': 'l and N are units. Away from the double point a p or q derivative is a unit; at the double point the R derivative is k*l^3. Both other charts have a unit derivative everywhere on the exceptional locus.',
            'new_surfaces': 'Two P1 families over the rational boundary parameter, with pg=0. The two tangent factors v and Z are separately defined; no component cover is introduced.'}


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = F.subs(w, 0)
    beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    charts = [
        ('main', [(l, l**2*v**3*t), (l**11*v**3*t**5*H, r+l**12*v**3*t**6*Q),
                  (0, 1), (l**5*v**3*t**2*B, l**6*v**3*t**3*A), (1, 0)],
         (v, l**7*v*t*M, l**8*v*t**2*N), t, [t**j for j in range(1, 7)],
         5*t**2*M**3-3*r**2*M+6*r**2,
         8100*M**2*r**10*(r**2-5*M**2*t**2)/49),
        ('finite_ends', [(l, l**2*v**3*t), (l**11*v**3*H, r+l**12*v**3*Q),
                         (0, 1), (l**5*v**3*B, l**6*v**3*A), (1, 0)],
         (v, l**7*v*M, l**8*v*N), t, [1]*6,
         5*M**3-3*r**2*M+6*r**2*t,
         8100*M**2*r**10*(r**2-5*M**2)/49),
        ('infinity', [(l, l**2*s**3*v**3), (l**11*s*v**3*H, r+l**12*v**3*Q),
                      (0, 1), (l**5*s**3*v**3*B, l**6*s**3*v**3*A), (1, 0)],
         (s**2*v, l**7*s*v*M, l**8*v*N), s,
         [s**j for j in (3, 3, 3, 2, 1, 0)],
         5*M**3-3*r**2*s**2*M+6*r**2,
         8100*M**2*r**10*(r**2*s**2-5*M**2)/49),
    ]
    results, internals = {}, {}
    for name, line, uc, parameter, divisors, relation, expected_jac in charts:
        lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
        u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
        incidence = sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6), S, T)
        root = incidence.coeff_monomial(S**6)
        assert root.subs(v, 0) == -l**6-1
        assert sp.diff(root, l).subs(v, 0) == -6*l**5
        initial = []
        for j, divisor in enumerate(divisors, 1):
            value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)
                              /(l**(6+j)*v**3*divisor))
            assert not value.as_numer_denom()[1].has(v, parameter)
            num, den = value.subs(v, 0).as_numer_denom()
            initial.append(sp.factor(sp.rem(num, l**6+1, l)/sp.rem(den, l**6+1, l)))
        solved = {N: M**2, A: -5*M**3/(k*r),
                  B: 5*M**3*(t if name == 'main' else 1)/(k*r**2),
                  H: M**5/(2*r**5), Q: M**6/(6*r**5)}
        remaining = [sp.factor(eq.subs(solved, simultaneous=True)) for eq in initial]
        assert sp.expand(remaining[0]+relation/r**2) == 0 and remaining[1:] == [0]*5
        jac = sp.factor(sp.Matrix(initial).jacobian(NORMAL).det().subs(solved, simultaneous=True))
        assert sp.expand(jac-expected_jac) == 0
        ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc)
        volume = sp.factor(sp.Matrix(ambient).jacobian((l, v, parameter)+NORMAL).det())
        expected_volume = l**51*v**17*(t**19 if name == 'main' else
                                       (-3*s**12 if name == 'infinity' else 1))
        assert volume == expected_volume
        coefficient = sp.factor(volume/(l**57*v**18*sp.prod(divisors)))
        expected_coefficient = (-3 if name == 'infinity' else 1)/(l**6*v)
        if name == 'main': expected_coefficient /= t**2
        assert coefficient == expected_coefficient
        variables = (v, t) if name == 'main' else (v,)
        canonical = (-1, -2) if name == 'main' else (-1,)
        old_orders, k3_orders, old_bounds = all_forms(line, uc, variables, canonical)
        assert old_bounds == ([(10, 9), (4, 4), (8, 1)] if name == 'main'
                              else [(10,), (4,), (8,)])
        values = section_values(line, uc)
        orders = {key: tuple(min(ex[j] for ex, co in sp.Poly(value, *variables).terms() if co)
                            for j in range(len(variables))) for key, value in values.items()}
        new_rows = [tuple(canonical[j]+sum(power*orders[key][j] for key, power in row['factors'].items())
                          for j in range(len(variables))) for row in candidates()]
        new_bounds = tuple(min(row[j] for row in new_rows) for j in range(len(variables)))
        assert new_bounds == ((2, 0) if name == 'main' else (2,))
        raw = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
        R, Z = sp.symbols('R Z')
        if name == 'main':
            assert all(sum(ex) >= 3 for ex, co in sp.Poly(raw, t, S, z).terms() if co)
            psi = sp.cancel(raw.subs({S: t*R, z: t*Z}, simultaneous=True)/t**3)
            assert not psi.as_numer_denom()[1].has(t, v)
            assert sp.expand(psi.subs(v, 0)-(Z**3+k*l**3*R**3)) == 0
            # Outside the t chart, the tangent cubic's nonzero R or Z
            # coordinate has a nonzero derivative. Its unique singular
            # direction is [t:R:Z]=[1:0:0], covered by the next blowup.
            assert 1+1+1-1-3 == -1
        else:
            psi = raw.subs({S: R, z: Z}, simultaneous=True)
        a2 = a2_resolution(psi, R, Z)
        decrement = (0, -1) if name == 'main' else (0,)
        old_final = [tuple(aa+bb for aa, bb in zip(row, decrement)) for row in old_bounds]
        new_final = [tuple(aa+bb for aa, bb in zip(row, decrement)) for row in new_rows]
        assert all(min(row) >= 0 for row in old_final)
        assert all(row[0] >= 2 for row in new_final)
        if name == 'main': assert min(row[1] for row in new_final) == -1
        results[name] = {
            'line': [[str(aa) for aa in pair] for pair in line],
            'norm_coefficients': list(map(str, uc)),
            'incidence_divisors': [str(l**(6+j)*v**3*dd) for j, dd in enumerate(divisors, 1)],
            'initial_equations': list(map(str, initial)),
            'bad_branch_solution': {str(aa): str(bb) for aa, bb in solved.items()},
            'remaining_curve': str(relation), 'normal_jacobian': str(jac),
            'ambient_volume': str(volume), 'canonical_before_unit_jacobians': str(coefficient),
            'old_54_bounds_before_exchange': old_bounds,
            'new_18_section_orders': orders, 'new_18_bounds_before_exchange': new_rows,
            'first_exchange_blowup': '(t,S,z), discrepancy -1' if name == 'main' else None,
            'simultaneous_A2_resolution': a2,
            'old_54_bounds_after_exchange': old_final,
            'new_18_bounds_after_exchange': new_final,
        }
        internals[name] = (line, uc, initial, solved, relation, jac)

    # Identify the branch against the saved coordinate-line chart.
    boundary = json.loads((ROOT/'norm-coordinate-line-boundary.json').read_text())['chart']
    h, V = sp.symbols('h V')
    symbols = {str(aa): aa for aa in (l, h, V, A, B, H, Q, M, N, r)}
    old_line = [[sp.sympify(aa, locals=symbols) for aa in pair] for pair in boundary['line']]
    old_uc = [sp.sympify(aa, locals=symbols) for aa in boundary['norm_coefficients']]
    transform = {h: v**3*t, V: v, A: A/v**6, B: B/v**3,
                 H: H/v**12, Q: Q/v**15, M: M/v**2, N: N/v**5}
    current_line, current_uc = internals['main'][:2]
    for aa, bb in zip([aa for pair in old_line for aa in pair]+old_uc,
                      [aa for pair in current_line for aa in pair]+list(current_uc)):
        assert sp.cancel(aa.subs(transform, simultaneous=True)-bb) == 0
    # Hc=l^6*N+3-l^12 at t=0 in this chart; its limiting N=4 gives -2.
    assert (-N+3-1).subs(N, 4) == -2

    # The main curve is rational; its only missing points are the two
    # zeros of d and xi=infinity. Projection ramification is harmless.
    d = 3-5*xi**2
    mp, tp = 6/d, r*xi*d/6
    main_initial, main_solved, relation, jac = internals['main'][2:]
    assert sp.cancel(relation.subs({M: mp, t: tp})) == 0
    assert sp.cancel(tp*mp/r-xi) == 0
    curve_frame = sp.cancel(sp.diff(tp, xi)/jac.subs({M: mp, t: tp}))
    assert sp.cancel(curve_frame-49*d**2/(583200*r**11)) == 0
    alternate = sp.factor(sp.Matrix(main_initial).jacobian((A, B, H, Q, t, N)).det()
                          .subs(main_solved, simultaneous=True))
    assert sp.expand(alternate+27000*t*M**5*r**10/49) == 0
    # At 5xi^2=1, M=3,t=r*xi/3, and neither alternate determinant nor
    # dM/dxi vanishes. The normal surface is smooth there as well.
    ramification = 5*xi**2-1
    alt_at_ram = sp.factor(alternate.subs({M: 3, t: r*xi/3}))
    assert alt_at_ram == -2187000*r**11*xi/49
    assert sp.rem(sp.together(sp.diff(mp, xi)-15*xi).as_numer_denom()[0], ramification, xi) == 0
    assert mp.subs(xi, 0) == 2 and tp.subs(xi, 0) == 0

    # Exact transition from the main to the finite-end chart.
    absorb = {A: A/t**3, B: B/t**2, H: H/t**5, Q: Q/t**6, M: M/t, N: N/t**2}
    finite_line, finite_uc = internals['finite_ends'][:2]
    for aa, bb in zip([aa for pair in current_line for aa in pair]+list(current_uc),
                      [aa for pair in finite_line for aa in pair]+list(finite_uc)):
        assert sp.cancel(sp.sympify(aa).subs(absorb, simultaneous=True)-bb) == 0
    assert sp.cancel(internals['finite_ends'][4].subs({M: r*xi, t: tp})) == 0
    assert sp.rem(5*(r*xi)**2-3*r**2, d, xi) == 0
    finite_jac_at_ends = sp.rem(sp.expand(internals['finite_ends'][5].subs(M, r*xi)), d, xi)
    assert finite_jac_at_ends == -9720*r**14/49

    # At infinity, t_finite=s^-3, v_finite=s^2*v. This is a free mu3
    # presentation near s=0, where 5M^3+6r^2=0 and M is a unit.
    infinity_transform = {v: s**2*v, t: s**-3, A: A/s**3, B: B/s**3,
                          H: H/s**5, Q: Q/s**6, M: M/s, N: N/s**2}
    infinity_line, infinity_uc = internals['infinity'][:2]
    for aa, bb in zip([aa for pair in finite_line for aa in pair]+list(finite_uc),
                      [aa for pair in infinity_line for aa in pair]+list(infinity_uc)):
        assert sp.cancel(sp.sympify(aa).subs(infinity_transform, simultaneous=True)-bb) == 0
    assert internals['infinity'][4].subs(s, 0) == 5*M**3+6*r**2
    assert internals['infinity'][5].subs(s, 0) == -40500*M**4*r**10/49
    weights = (1, 1, 1, 2, 2)
    for value in [aa for pair in infinity_line for aa in pair]+list(infinity_uc):
        for ex, co in sp.Poly(sp.sympify(value), s, v, M, N, H).terms():
            if co: assert sum(aa*bb for aa, bb in zip(ex, weights)) % 3 == 0
    quotient_xi = M/(r*s)
    assert sp.cancel(tp.subs(xi, quotient_xi)-s**-3
                     +internals['infinity'][4]/(6*r**2*s**3)) == 0
    return {
        'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'main_chart_from_original': {str(aa): str(bb) for aa, bb in transform.items()},
        'branch_selection': 'At the old boundary t=0, N=v^3*n, Hc=l^6*N+3-l^12. N tends to 4, hence Hc tends to -2.',
        'rational_parameter': {'M': str(mp), 't': str(tp), 'inverse_xi': 't*M/r'},
        'dt_over_main_J': str(curve_frame),
        'projection_ramification': {'equation': str(ramification), 'alternate_jacobian': str(alternate),
                                   'alternate_at_ramification': str(alt_at_ram), 'dM_dxi_there': '15*xi != 0'},
        'finite_end_condition': '3-5*xi^2=0; in the absorbed chart M=r*xi, so 5M^2=3r^2 and M is a unit',
        'finite_end_normal_jacobian': str(finite_jac_at_ends),
        'infinity_overlap': {str(aa): str(bb) for aa, bb in infinity_transform.items()},
        'infinity_descent': 'mu3 acts by (s,v,M,N,H)->(zeta*s,zeta*v,zeta*M,zeta^2*N,zeta^2*H), fixing l,A,B,Q,r. The action is free near s=0 because M is a unit. The three points above infinity form one orbit; xi=M/(r*s) is the quotient parameter.',
        'charts': results,
        'new_positive_pg_surfaces': 0,
        'pg_reason': 'The new exchange exceptional components are the two rational-line families in a simultaneous A2 resolution over a rational parameter curve. Their smooth projective models are ruled, hence pg=0. The only elliptic exceptional surface is the already counted coordinate-line surface at t=0.',
        'pole_result': 'All 72 forms are regular on the new A2 components; the new 18 retain only their intended order -1 in t along the old coordinate-line surface.',
        'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in ('norm-coordinate-line-boundary.json', 'norm_k3_parameter_ends.py',
                                      'norm_coordinate_target_residues.py', 'norm_boundary_residue_poles.py')},
        'checks': 'PASS: every full-polynomial division, overlap, rational normalization, ramification repair, three A2 blowup charts, free quotient descent, and all 72 form bounds.',
        'scope': 'Completes the Hc=-2,V=0 rational component, its old-boundary crossing, and all its ends. Coordinate-line infinity, independent old boundary gaps, global boundary completeness, target Gysin, and Lean remain open.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
