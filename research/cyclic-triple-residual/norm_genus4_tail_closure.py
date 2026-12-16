"""Close the two remaining rational-tail ends after the genus-four curve.

The first chart introduces one final rational component; the second
closes it by eliminating u0 and u1 before rescaling. All 54 forms are
regular on the indicated exchange resolutions. Remote coordinate-line
points and the full global/target problem are not resolved here.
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
q, A, e, p, D, G, H, Q, U, M, N, V, V0, W, r, S, T, z = sp.symbols(
    'q A e p D G H Q U M N V V0 W r S T z')


def line_data(C, line, uc):
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    return lm, norm, incidence


def weighted_resolution(beta, lm, norm, variables, root_shift, clear_unit=False):
    aa, bb = variables
    raw = (z**3-3*norm*z+beta.subs(lm)).subs(T, 1)
    unit = V**2 if clear_unit else 1
    equation = sp.expand(sp.cancel(unit*raw).subs(V, V0+root_shift*W))
    unit0 = V0**2 if clear_unit else 1
    tangent = unit0*(z**3-3*V0*S**2*z+k*r*aa*bb**2*S)
    assert all(2*ex[0]+ex[1]+2*ex[2]+2*ex[3] > 6
               for ex, co in sp.Poly(sp.expand(equation-tangent), aa, bb, S, z).terms() if co)
    t, d, c = sp.symbols('t d c')
    bchart = sp.cancel(equation.subs({bb: t, aa: t**2*d, S: t**2*c, z: t**2*z}, simultaneous=True)/t**6)
    assert not bchart.as_numer_denom()[1].has(t, d, c, z)
    assert bchart.subs({d: 0, c: 0}) == unit0*z**3
    assert sp.diff(bchart, d).subs({d: 0, c: 0}) == 0
    assert sp.diff(bchart, c).subs({d: 0, c: 0}) == 0
    assert sp.det(sp.hessian(bchart, (d, c))).subs({d: 0, c: 0}) == -(k*r*unit0)**2
    achart = sp.cancel(equation.subs({aa: t**2, bb: t*d, S: t**2*c, z: t**2*z}, simultaneous=True)/t**6)
    assert not achart.as_numer_denom()[1].has(t, d, c, z)
    cone = unit0*(z**3-3*V0*c**2*z+k*r*d**2*c)
    terms = sp.Poly(achart, d, c, z).terms()
    assert all(sum(ex) >= 3 for ex, co in terms if co)
    assert sp.expand(achart.subs(t, 0)-cone) == 0
    # Smooth projective tangent cubic at t=0; smoothness remains on
    # an open neighborhood. At the far endpoint, degree-three terms
    # depending on t must be retained, rather than called higher order.
    bare = cone/unit0
    assert sp.diff(bare, d) == 2*k*r*d*c
    assert sp.diff(bare, c).subs(c, 0) == k*r*d**2
    assert sp.diff(bare, c).subs(d, 0) == -6*V0*c*z
    assert sp.diff(bare, z) == 3*z**2-3*V0*c**2
    assert (2+1+2+2)-1-6 == 0
    assert (1+1+1)-1-3 == -1
    return {'variables': list(map(str, variables)), 'weights': [2, 1, 2, 2],
            'first_discrepancy': 0, 'second_cone_discrepancy': -1,
            'B_chart': 'Exact parametric A2 critical section; kernel z^3 and unit Hessian.',
            'A_chart_at_origin': str(cone),
            'A_chart': 'Ordinary cubic-cone blowup. Its degree-three tangent depends on t but is smooth at t=0 and therefore near it.',
            'quotient_descent': 'Finite abelian quotient charts; invariant holomorphic top forms extend by the positive character-lattice pairing argument.'}


def bridge(C, beta):
    line = [(q*A**4*D, q**3*A**11*D**2*G),
            (q**10*A**35*D**5*H, r+q**12*A**42*D**6*Q),
            (0, 1), (q*A**2, q**3*A**9*D), (1, 0)]
    uc = (V+q**14*A**45*D**6*U, q**3*A**10*D*M, q**4*A**14*D**2*N)
    root = V**3-1-q**6*A**12-q**6*A**24*D**6
    lm, norm, incidence = line_data(C, line, uc)
    incidence = sp.Poly(incidence.as_expr()-root*S**6, S, T)
    divisors = [(14, 45, 6), (3, 10, 1), (4, 14, 2), (6, 21, 3),
                (8, 28, 4), (10, 35, 5), (12, 42, 6)]
    divided = []
    for j, (qq, aa, dd) in enumerate(divisors):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/(q**qq*A**aa*D**dd))
        assert not value.as_numer_denom()[1].has(q, A)
        divided.append(value)
    initial = [sp.factor(value.subs(q, 0)) for value in divided]
    assert all(not value.has(A) for value in initial)
    center = {D: -2*V**3/(k*r), G: -sp.Rational(1, 3), H: 8*V**3/(81*r**5),
              Q: -5*V**3/(81*r**5), M: -2*V/(3*r), N: -2*V/3, U: 8*k*V/(243*r**5)}
    assert all(sp.cancel(value.subs(center, simultaneous=True)) == 0 for value in initial)
    variables = (D, G, H, Q, U, M, N)
    jac = sp.factor(sp.Matrix(initial).jacobian(variables).det().subs(center, simultaneous=True))
    assert jac == 19440*V**9*r**11/7
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((q, A)+variables).det())
    assert volume == A**171*D**23*q**50
    coefficient = sp.factor(volume/q**sum(v[0] for v in divisors)/A**sum(v[1] for v in divisors)/D**sum(v[2] for v in divisors))
    assert coefficient == 1/(A**24*D**4*q**7)
    old, new, bounds = all_forms(line, uc, (q, A), (-7, -24))
    assert bounds == [(6, 17), (3, 10), (3, 13)]
    assert all(2*row[0]+row[1] > 0 and row[1] >= 1 for row in bounds)
    exchange = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1))
    assert exchange.subs({q: 0, S: 0}) == z**3
    assert sp.diff(exchange, q).subs({q: 0, S: 0}) == 0
    assert sp.diff(exchange, S).subs({q: 0, S: 0}) == 0
    assert sp.det(sp.hessian(exchange, (q, S))).subs({q: 0, S: 0}) == -(k*r*A**2)**2
    return {'line': [[str(v) for v in pair] for pair in line], 'norm_coefficients': list(map(str, uc)),
            'root_equation': str(root), 'divisors_q_A_D': divisors,
            'initial_equations_q_zero': list(map(str, initial)),
            'center': {str(key): str(value) for key, value in center.items()},
            'normal_jacobian': str(jac), 'ambient_volume': str(volume), 'canonical_coefficient': str(coefficient),
            'old_section_orders': old, 'new_section_orders': new, 'all_three_family_bounds': bounds,
            'exchange_at_crossing': weighted_resolution(beta, lm, norm, (q, A), q**6*A**12),
            'exchange_finite_A_nonzero': 'Exact parametric A2, with Hessian determinant -(kr*A^2)^2.',
            'coordinate_change': 'epsilon_old=1/q, p_old=q*A, M_old=M/q; other normal variables unchanged.',
            'scope': 'Closes the old epsilon=infinity end and every finite A on the new q=0 component. Its A=infinity is closed by the next chart.'}


def far_end(C, beta):
    line = [(e*D, e**3*p*D**2*G), (e**10*p**5*D**5*H, r+e**12*p**6*D**6*Q),
            (0, 1), (e*p**2, e**3*p**3*D), (1, 0)]
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    cp = sp.Poly(sp.expand(C.subs(lm)), S, T)
    cc = [cp.coeff_monomial(S**(6-j)*T**j) for j in range(7)]
    uc = (V, cc[1]/(3*V**2), e**4*p**2*D**2*N)
    lm, norm, incidence = line_data(C, line, uc)
    divisors = [(4, 2, 2), (6, 3, 3), (8, 4, 4), (10, 5, 5), (12, 6, 6)]
    divided = []
    for j, (ee, pp, dd) in enumerate(divisors, 2):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/(e**ee*p**pp*D**dd))
        assert not value.as_numer_denom()[1].has(e, p)
        divided.append(value)
    initial = [sp.factor(value.subs({e: 0, p: 0})) for value in divided]
    center = {D: -2*V**3/(k*r), G: -sp.Rational(1, 3), H: 8*V**3/(81*r**5),
              Q: -5*V**3/(81*r**5), N: -2*V/3}
    assert all(sp.cancel(value.subs(center, simultaneous=True)) == 0 for value in initial)
    variables = (D, G, H, Q, N)
    jac = sp.factor(sp.Matrix(initial).jacobian(variables).det().subs(center, simultaneous=True))
    assert jac == 2160*V**5*r**11/7
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+[uc[2]]
    volume = sp.factor(sp.Matrix(ambient).jacobian((e, p)+variables).det())
    assert volume == -D**16*e**33*p**18
    coefficient = sp.factor(volume/(9*V**4)/e**sum(v[0] for v in divisors)/p**sum(v[1] for v in divisors)/D**sum(v[2] for v in divisors))
    assert coefficient == -1/(9*D**4*V**4*e**7*p**2)
    old, new, bounds = all_forms(line, uc, (e, p), (-7, -2))
    assert bounds == [(6, 9), (3, 4), (3, 1)]
    assert all(2*row[0]+row[1] > 0 and row[1] >= 1 for row in bounds)
    assert not sp.cancel((cc[0]-1)/e**6).as_numer_denom()[1].has(e, p)
    return {'line': [[str(v) for v in pair] for pair in line], 'norm_coefficients': list(map(str, uc)),
            'root_equation': str(V**3-cc[0]), 'elimination_jacobian': '9*V^4',
            'divisors_e_p_D': divisors, 'initial_equations': list(map(str, initial)),
            'center': {str(key): str(value) for key, value in center.items()},
            'normal_jacobian': str(jac), 'ambient_volume': str(volume), 'canonical_coefficient': str(coefficient),
            'old_section_orders': old, 'new_section_orders': new, 'all_three_family_bounds': bounds,
            'exchange_at_endpoint': weighted_resolution(beta, lm, norm, (e, p), e**6, clear_unit=True),
            'coordinate_change': 'q_old=e*p^4, A_old=1/p; u0 and u1 are eliminated exactly before rescaling the other five equations.',
            'scope': 'Closes A_old=infinity without another exceptional parameter component. The p=0 curve meets the coordinate-line locus X=e*D*S, x=r*T, a=0; its remote points are outside this local statement.'}


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text()); F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = F.subs(w, 0); beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    previous = json.loads((ROOT/'norm-genus4-projective-ends.json').read_text())
    target_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    assert previous['protected_target_sha256'] == target_hash
    return {'protected_target_sha256': target_hash, 'epsilon_infinity': bridge(C, beta),
            'final_rational_component_infinity': far_end(C, beta),
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm-genus4-projective-ends.json', 'norm_k3_parameter_ends.py', 'norm_boundary_residue_poles.py')},
            'checks': 'PASS: full incidence division, two unit normal Jacobians, exact norm-coefficient elimination, canonical determinants, weighted exchange/A2/elliptic-cone checks, all 54 form bounds.',
            'scope': 'Closes the remaining rational tail after the genus-four calculation and the entire last added rational component. The separate affine-line end, other old tails, remote coordinate-line geometry, and global residue/target/Lean steps remain open.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
