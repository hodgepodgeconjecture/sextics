"""Close the five remaining projective points of the displayed genus-four curve.

Four lambda=0 points have smooth rescaled charts. The final lambda=infinity
point has a smooth crossing with a new rational parameter curve. All 54
forms are regular on these local exchange resolutions. A further weighted
chart closes the new curve's infinity, exposing a second rational curve
whose far end, and the separate affine-line infinity, remain open.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_k3_parameter_ends import all_forms

ROOT = Path(__file__).resolve().parent
k = sp.Rational(5, 7)
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
s, tau, h, L, D, E, G, H, Q, U, M, N, V, r, S, T, c, z = sp.symbols(
    's tau h L D E G H Q U M N V r S T c z')


def incidence(C, line, uc, root):
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    coeff = sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6-root*S**6), S, T)
    return lm, norm, [coeff.coeff_monomial(S**(6-j)*T**j) for j in range(7)]


def four_zero_points(C, beta):
    line = [(s**5*E, s**13*G), (s**40*H, r+s**48*Q),
            (0, 1), (s, s**9*tau), (1, 0)]
    uc = (V+s**48*U, s**8*M, s**16*N)
    root = V**3-1-s**6-s**30*E**6
    lm, norm, coefficients = incidence(C, line, uc, root)
    orders = (48, 8, 16, 24, 32, 40, 48)
    divided = []
    for coefficient, power in zip(coefficients, orders):
        value = sp.cancel(coefficient/s**power)
        assert not value.as_numer_denom()[1].has(s, tau)
        divided.append(value)
    initial = [sp.factor(value.subs({s: 0, tau: 0})) for value in divided]
    quartic = c**4+c**3-2*c**2+2*c-1
    assert sp.discriminant(quartic, c) == -475
    assert sp.gcd(quartic, c*(c+2)) == 1
    center = {E: k*r*(c+2)/9, M: V*k**2*r**2*(c+2)/27,
              N: V*k**4*r**4*(c+2)**2*(c**2+c-1)/(2187*c),
              G: k**3*r**3*(c+2)**2*(2*c-1)/(729*c)}
    center[H] = (3*center[M]*center[N]**2-k*r*center[G]**3)/(6*r**5)
    center[Q] = center[N]**3/(6*r**5)
    center[U] = k*center[E]*center[H]/(3*V**2)

    def reduced_numerator(expr):
        numerator = sp.cancel(expr).as_numer_denom()[0]
        return sp.factor(sp.rem(sp.rem(numerator, V**3-1, V), quartic, c))

    assert all(reduced_numerator(value.subs(center, simultaneous=True)) == 0 for value in initial)
    variables = (E, G, H, Q, U, M, N)
    jac = sp.factor(sp.Matrix(initial).jacobian(variables).det().subs(center, simultaneous=True))
    numerator, denominator = sp.cancel(jac).as_numer_denom()
    assert sp.gcd(denominator, quartic) == 1
    reduced = reduced_numerator(jac)
    assert sp.gcd(sp.Poly(reduced, c), sp.Poly(quartic, c)).degree() == 0
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((s, tau)+variables).det())
    assert volume == s**187
    assert sum(orders) == 216
    old, new, bounds = all_forms(line, uc, (s,), (-29,))
    assert bounds == [(14,), (9,), (15,)]
    exchange = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1))
    assert exchange.subs({s: 0, S: 0}) == z**3
    assert sp.diff(exchange, s).subs({s: 0, S: 0}) == 0
    assert sp.diff(exchange, S).subs({s: 0, S: 0}) == 0
    assert sp.det(sp.hessian(exchange, (s, S))).subs({s: 0, S: 0}) == -(k*r)**2
    return {'line': [[str(aa), str(bb)] for aa, bb in line],
            'norm_coefficients': list(map(str, uc)), 'root_equation': str(root),
            'incidence_orders_s': orders, 'initial_equations': list(map(str, initial)),
            'center_quartic': str(quartic), 'quartic_discriminant': -475,
            'centers': {str(key): str(value) for key, value in center.items()},
            'normal_jacobian_on_centers': str(jac),
            'normal_jacobian_reduced_numerator': str(reduced),
            'normal_jacobian_numerator_and_denominator_coprime_to_quartic': True,
            'ambient_volume': str(volume), 'canonical_coefficient': 's^-29 times a unit',
            'old_section_orders': old, 'new_section_orders': new, 'all_three_family_bounds': bounds,
            'coordinate_change': 'E=tau*E_old, G=tau^2*G_old, H=tau^5*H_old, Q=tau^6*Q_old, U=tau^6*U_old, M=tau*M_old, N=tau^2*N_old; s and tau unchanged.',
            'point_identification': 'c=delta/eta at the four projective infinity points; lambda*eta tends to (c+2)/3, and nu/eta^2 tends to (c^2+c-1)/(3c). These yield exactly the displayed rescaled centers.',
            'exchange_resolution': 'Exact parametric A2: critical section s=S=0, kernel z^3, Hessian determinant -(kr)^2. Its crepant resolution preserves the bounds.',
            'scope': 'Closes all four lambda=0 projective infinity points. No additional parameter component is introduced. The zero solution of the rescaled initial system is not covered by this unit-Jacobian assertion.'}


def rational_tail_infinity(beta, line, uc, divided, center, expected_jac):
    epsilon, p = sp.symbols('epsilon p')
    mapping = {h: epsilon*p**3, L: 1/p}
    line = [[sp.factor(sp.sympify(value).subs(mapping, simultaneous=True)) for value in pair] for pair in line]
    uc = [sp.factor(value.subs(mapping, simultaneous=True)) for value in uc]
    transformed = [sp.cancel(value.subs(mapping, simultaneous=True)) for value in divided]
    assert all(not value.as_numer_denom()[1].has(epsilon, p) for value in transformed)
    initial = [sp.factor(value.subs(p, 0)) for value in transformed]
    solution = dict(center)
    solution[M] = (k*r+k*epsilon*center[D])/(3*V**2)
    assert all(sp.cancel(value.subs(solution, simultaneous=True)) == 0 for value in initial)
    variables = (D, G, H, Q, U, M, N)
    jac = sp.factor(sp.Matrix(initial).jacobian(variables).det().subs(solution, simultaneous=True))
    assert jac == expected_jac
    determinant = sp.det(sp.Matrix([epsilon*p**3, 1/p]).jacobian((epsilon, p)))
    assert determinant == -p
    coefficient = sp.factor((1/(D**4*h**18*L**29)).subs(mapping, simultaneous=True)*determinant)
    assert coefficient == -1/(D**4*epsilon**18*p**24)
    old, new, bounds = all_forms(line, uc, (epsilon, p), (-18, -24))
    assert bounds == [(10, 17), (6, 10), (9, 13)]
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    V0, W = sp.symbols('V0 W')
    equation = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1).subs(V, V0+epsilon**6*p**12*W))
    tangent = z**3-3*V0*S**2*z+k*r*epsilon*p**2*S
    assert all(2*ex[0]+ex[1]+2*ex[2]+2*ex[3] > 6
               for ex, co in sp.Poly(sp.expand(equation-tangent), epsilon, p, S, z).terms() if co)
    assert all(sum(ex) >= 4 for ex, co in sp.Poly(sp.expand(equation-tangent), p, S, z).terms() if co)
    q, d, cc = sp.symbols('q d cc')
    pchart = sp.cancel(equation.subs({p: q, epsilon: q**2*d, S: q**2*cc, z: q**2*z}, simultaneous=True)/q**6)
    assert not pchart.as_numer_denom()[1].has(q, d, cc, z)
    assert pchart.subs({d: 0, cc: 0}) == z**3
    assert sp.diff(pchart, d).subs({d: 0, cc: 0}) == 0
    assert sp.diff(pchart, cc).subs({d: 0, cc: 0}) == 0
    assert sp.det(sp.hessian(pchart, (d, cc))).subs({d: 0, cc: 0}) == -(k*r)**2
    echart = sp.cancel(equation.subs({epsilon: q**2, p: q*d, S: q**2*cc, z: q**2*z}, simultaneous=True)/q**6)
    assert not echart.as_numer_denom()[1].has(q, d, cc, z)
    cone = z**3-3*V0*cc**2*z+k*r*d**2*cc
    assert all(sum(ex) >= 4 for ex, co in sp.Poly(sp.expand(echart-cone), d, cc, z).terms() if co)
    # The projective cubic is smooth: if its d derivative vanishes,
    # either d=0 or cc=0; the other two derivatives then force all zero.
    assert sp.diff(cone, d) == 2*k*r*d*cc
    assert sp.diff(cone, cc).subs(cc, 0) == k*r*d**2
    assert sp.diff(cone, cc).subs(d, 0) == -6*V0*cc*z
    assert sp.diff(cone, z) == 3*z**2-3*V0*cc**2
    assert (2+1+2+2)-1-6 == 0
    assert (1+1+1)-1-3 == -1
    assert all(2*row[0]+row[1] > 0 and row[1]-1 >= 0 for row in bounds)
    return {'coordinate_change': 'epsilon=h_old*L_old^3, p=1/L_old; thus h_old=epsilon*p^3.',
            'line': [[str(aa), str(bb)] for aa, bb in line],
            'norm_coefficients': list(map(str, uc)),
            'initial_equations_p_zero': list(map(str, initial)),
            'component': {str(key): str(value) for key, value in solution.items()},
            'normal_jacobian_all_finite_epsilon': str(jac),
            'canonical_coefficient': str(coefficient),
            'old_section_orders': old, 'new_section_orders': new, 'all_three_family_bounds': bounds,
            'exchange_tangent': str(tangent),
            'weighted_resolution': 'Weights (2,1,2,2) in (epsilon,p,S,z), discrepancy zero. The p chart is an exact A2 family. The epsilon chart is an ordinary cone over the displayed smooth plane cubic, discrepancy -1. Finite quotient charts add no poles for invariant holomorphic forms.',
            'smooth_cone_cubic': str(cone),
            'finite_epsilon_nonzero': 'The ordinary (p,S,z) cone has tangent z^3-3VS^2z+kr*epsilon*p^2*S, smooth projectively for epsilon nonzero. Its -1 discrepancy is absorbed by all three displayed p orders.',
            'scope': 'Closes L_old=infinity on the first added component and every finite epsilon of a second rational component p=0. Only epsilon=infinity remains on this new component.'}


def last_infinity(C, beta):
    line = [(h**3*L**5*D, h**8*L**13*D**2*G),
            (h**25*L**40*D**5*H, r+h**30*L**48*D**6*Q),
            (0, 1), (h*L, h**6*L**9*D), (1, 0)]
    uc = (V+h**31*L**48*D**6*U, h**6*L**8*D*M, h**10*L**16*D**2*N)
    root = V**3-1-h**6*L**6-h**18*L**30*D**6
    lm, norm, coefficients = incidence(C, line, uc, root)
    divisors = [(31, 48, 6), (6, 8, 1), (10, 16, 2), (15, 24, 3),
                (20, 32, 4), (25, 40, 5), (30, 48, 6)]
    divided = []
    for coefficient, (hh, ll, dd) in zip(coefficients, divisors):
        value = sp.cancel(coefficient/(h**hh*L**ll*D**dd))
        assert not value.as_numer_denom()[1].has(h, L)
        divided.append(value)
    initial = [sp.factor(value.subs({h: 0, L: 0})) for value in divided]
    center = {D: -2*V**3/(k*r), G: -sp.Rational(1, 3),
              H: 8*V**3/(81*r**5), Q: -5*V**3/(81*r**5),
              M: k*r/(3*V**2), N: -2*V/3, U: 8*k*V/(243*r**5)}
    assert all(sp.cancel(value.subs(center, simultaneous=True)) == 0 for value in initial)
    assert all(sp.expand(value.subs(h, 0)-value.subs({h: 0, L: 0})) == 0 for value in divided)
    variables = (D, G, H, Q, U, M, N)
    jac = sp.factor(sp.Matrix(initial).jacobian(variables).det().subs(center, simultaneous=True))
    assert jac == 97200*V**9*r**11/35
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((h, L)+variables).det())
    product = h**sum(row[0] for row in divisors)*L**sum(row[1] for row in divisors)*D**sum(row[2] for row in divisors)
    coefficient = sp.factor(volume/product)
    assert coefficient == 1/(D**4*h**18*L**29)
    old, new, bounds = all_forms(line, uc, (h, L), (-18, -29))
    assert bounds == [(10, 14), (6, 9), (9, 15)]

    V0, W = sp.symbols('V0 W')
    equation = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1).subs(V, V0+h**6*L**6*W))
    tangent = z**3-3*V0*S**2*z+k*r*h*L*S
    remainder = sp.expand(equation-tangent)
    assert all(ex[0] >= 3 and ex[1] >= 3 and sum(ex) >= 6
               for ex, co in sp.Poly(remainder, h, L, S, z).terms() if co)
    q, d, cc = sp.symbols('q d cc')
    for mapping in ({h: q, L: q*d, S: q*cc, z: q*z},
                    {L: q, h: q*d, S: q*cc, z: q*z}):
        chart = sp.cancel(equation.subs(mapping, simultaneous=True)/q**3)
        assert not chart.as_numer_denom()[1].has(q, d, cc, z)
        assert chart.subs({d: 0, cc: 0}) == z**3
        assert sp.diff(chart, d).subs({d: 0, cc: 0}) == 0
        assert sp.diff(chart, cc).subs({d: 0, cc: 0}) == 0
        assert sp.det(sp.hessian(chart, (d, cc))).subs({d: 0, cc: 0}) == -(k*r)**2
    assert (1+1+1+1)-1-3 == 0
    return {'line': [[str(aa), str(bb)] for aa, bb in line],
            'norm_coefficients': list(map(str, uc)), 'root_equation': str(root),
            'incidence_divisors_h_L_D': divisors, 'initial_equations': list(map(str, initial)),
            'center': {str(key): str(value) for key, value in center.items()},
            'normal_jacobian': str(jac), 'ambient_volume': str(volume),
            'canonical_coefficient': str(coefficient),
            'old_section_orders': old, 'new_section_orders': new, 'all_three_family_bounds': bounds,
            'coordinate_change': 'h=E_old, L=s_old/h, D=tau_old*h^3, G=G_old/h, M=M_old/h, U=U_old/h; H,Q,N unchanged.',
            'point_identification': 'At the fifth projective infinity point lambda*eta^3 tends to -2/3; D=3*lambda*eta^3/(kr) tends to -2/(kr), selecting the unit-D solution. V^3=1 on the component.',
            'exchange_tangent': str(tangent),
            'exchange_resolution': 'Crepant ordinary cubic blowup in (h,L,S,z), followed by exact A2 resolutions in its only two singular charts. All other exceptional points are smooth.',
            'new_rational_component': 'h=0, parameter L. The initial normal equations and their Jacobian are independent of L, so every finite L is controlled. The next chart closes L=infinity.',
            'tail_infinity': rational_tail_infinity(beta, line, uc, divided, center, jac),
            'scope': 'Closes the fifth lambda=infinity point and the entire first added rational component. A second rational component is controlled for finite epsilon; its infinity and the separate old affine-line infinity remain open.'}


def main():
    target = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(target.read_text()); F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = F.subs(w, 0); beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    target_hash = hashlib.sha256(target.read_bytes()).hexdigest()
    previous = json.loads((ROOT/'norm-xy-exception-curve.json').read_text())
    assert previous['protected_target_sha256'] == target_hash
    assert sp.sympify(previous['infinity_quartic']).subs(sp.Symbol('d'), c) == c**4+c**3-2*c**2+2*c-1
    return {'protected_target_sha256': target_hash,
            'four_lambda_zero_points': four_zero_points(C, beta),
            'last_lambda_infinity_point': last_infinity(C, beta),
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm-xy-exception-curve.json', 'norm_k3_parameter_ends.py', 'norm_boundary_residue_poles.py')},
            'checks': 'PASS: full original-polynomial divisions, four simple quartic centers and unit normal Jacobians, infinity and rational-tail crossing charts, canonical determinants, exact crepant/A2 and weighted elliptic-cone exchange resolutions, all 54 form bounds.',
            'scope': 'Together with the preceding finite and return charts, every point of the displayed genus-four parameter curve is controlled, as is the first added rational component. A second added component is controlled only for finite epsilon. Its infinity, the separate affine-line infinity, and other boundary/global/target-specific steps remain open; no Lean certificate is asserted.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
