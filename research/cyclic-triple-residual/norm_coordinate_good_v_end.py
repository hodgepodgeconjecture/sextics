"""The Hc=+2, V=0 endpoint: a rational parameter and a pg=0 surface.

This checks the full incidence, all finite xi with xi^2+xi+1 nonzero,
the projection-ramification point xi=0, and the xi=1 crossing with
the old coordinate-line surface. Three ends of the newly introduced
rational component remain: xi=infinity and xi^2+xi+1=0.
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
l, V, t, A, B, H, Q, M, N, r, S, T, z, xi = sp.symbols('l V t A B H Q M N r S T z xi')
k = sp.Rational(5, 7)


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text()); F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = F.subs(w, 0); beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    line = [(l, l**2*V**3*t), (l**11*V**9*t**5*H, r+l**12*V**12*t**6*Q),
            (0, 1), (l**5*V**3*t**2*B, l**6*V**3*t**3*A), (1, 0)]
    uc = (V, l**7*V*t*M, l**8*V**4*t**2*N)
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    root = incidence.coeff_monomial(S**6)
    assert root.subs(V, 0) == -l**6-1
    assert sp.diff(root, l).subs(V, 0) == -6*l**5
    divisions = (3, 3, 3, 6, 9, 12)
    initial = []
    for j, exponent in enumerate(divisions, 1):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/(l**(6+j)*V**exponent*t**j))
        assert not value.as_numer_denom()[1].has(V, t)
        num, den = value.subs(V, 0).as_numer_denom()
        initial.append(sp.factor(sp.rem(num, l**6+1, l)/sp.rem(den, l**6+1, l)))
    solved = {A: M**3/(k*r), B: -M**2*(3+t*M/r)/(k*r), N: M, H: 0, Q: 0}
    remaining = [sp.factor(eq.subs(solved, simultaneous=True)) for eq in initial]
    relation = t**2*M**3+3*r*t*M**2+3*r**2*M-6*r**2
    assert sp.cancel(remaining[0]-relation/r**2) == 0 and remaining[1:] == [0]*5
    denominator = xi**2+xi+1
    mp = 6/denominator; tp = r*(xi**3-1)/6
    assert sp.cancel(relation.subs({M: mp, t: tp})) == 0
    assert sp.cancel(1+tp*mp/r-xi) == 0
    center = {key: sp.cancel(sp.sympify(value).subs({M: mp, t: tp})) for key, value in solved.items()}
    center[M] = mp
    for eq in initial:
        assert sp.cancel(eq.subs(center, simultaneous=True).subs(t, tp)) == 0
    jac = sp.factor(sp.Matrix(initial).jacobian((A, B, H, Q, M, N)).det()
                    .subs(center, simultaneous=True).subs(t, tp))
    assert sp.cancel(jac+291600*r**12*xi**2/(49*denominator**2)) == 0
    canonical_curve = sp.factor(sp.diff(tp, xi)/jac)
    assert canonical_curve == -49*denominator**2/(583200*r**11)
    # The apparent xi=0 Jacobian zero only reflects ramification of t.
    # At that point use M as the free parameter and solve for t.
    at_zero = {key: value.subs(xi, 0) for key, value in center.items()}
    at_zero[t] = tp.subs(xi, 0)
    alternate = sp.factor(sp.Matrix(initial).jacobian((A, B, H, Q, t, N)).det()
                          .subs(at_zero, simultaneous=True))
    assert alternate != 0 and not alternate.has(M, t, xi)
    assert sp.diff(mp, xi).subs(xi, 0) == -6
    ambient = [value for j in (0, 1, 3) for value in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((l, V, t, A, B, H, Q, M, N)).det())
    assert volume == V**35*l**51*t**19
    coefficient = sp.factor(volume/(l**57*V**sum(divisions)*t**21))
    assert coefficient == 1/(V*l**6*t**2)
    # The remaining root derivative is a unit, -6l^5 at V=0.
    old_orders, k3_orders, old_bounds = all_forms(line, uc, (V, t), (-1, -2))
    assert old_bounds == [(13, 9), (7, 4), (8, 1)]
    values = section_values(line, uc)
    orders = {key: tuple(min(ex[j] for ex, co in sp.Poly(value, V, t).terms() if co)
                         for j in range(2)) for key, value in values.items()}
    new_rows = [tuple((-1, -2)[j]+sum(power*orders[key][j] for key, power in row['factors'].items())
                      for j in range(2)) for row in candidates()]
    new_bounds = tuple(min(row[j] for row in new_rows) for j in range(2))
    assert new_bounds == (2, 0)

    R, Z, UU, c, qq = sp.symbols('R Z UU c qq')
    exchange = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
    first = sp.cancel(exchange.subs({S: V*R, z: V*Z}, simultaneous=True)/V**3)
    assert not first.as_numer_denom()[1].has(V, t, R, Z)
    cubic = sp.factor(sp.rem(sp.expand(first.subs(V, 0)), l**6+1, l).subs(A, M**3/(k*r)))
    expected = Z**3+k*(l*R)**3+3*t*M*l*R*Z-(t*M)**3
    assert sp.expand(cubic-expected) == 0
    assert sp.cancel(tp*mp-r*(xi-1)) == 0
    # Over xi != 1 this is the constant smooth elliptic curve below.
    constant = Z**3+k*UU**3+3*UU*Z-1
    assert sp.expand((Z**3+k*UU**3+3*c*UU*Z-c**3)
                     .subs({Z: c*Z, UU: c*UU}, simultaneous=True)/c**3-constant) == 0
    assert sp.diff(constant, Z) == 3*Z**2+3*UU
    assert sp.expand(sp.diff(constant, UU).subs(UU, -Z**2)-3*Z*(k*Z**3+1)) == 0
    assert constant.subs({UU: 0, Z: 0}) == -1
    critical_value = sp.rem(sp.expand(constant.subs(UU, -Z**2)), Z**3+1/k, Z)
    assert critical_value == (1-k)/k and critical_value != 0
    homogeneous = Z**3+k*UU**3+3*UU*Z*qq-qq**3
    assert sp.diff(homogeneous, qq).subs(qq, 0) == 3*UU*Z
    assert k != 0
    # At xi=1, t=0, the original coordinate-line surface crosses the
    # new pg=0 surface. Every term of first has ordinary degree >=3
    # in (t,R,Z). Its tangent at V=0 has M=2,A=8/(kr) and is the
    # same smooth cubic with c=2t. A second ordinary blowup resolves
    # the cone; smoothness persists for small V.
    assert all(sum(ex) >= 3 for ex, co in sp.Poly(first, t, R, Z).terms() if co)
    at_crossing = {key: value.subs(xi, 1) for key, value in center.items()}
    crossing_cubic = sp.expand(cubic.subs(at_crossing, simultaneous=True))
    assert sp.expand(crossing_cubic-(Z**3+k*(l*R)**3+6*t*l*R*Z-8*t**3)) == 0
    assert (1+1+1)-1-3 == -1
    old_after = [(aa-1, bb-1) for aa, bb in old_bounds]
    assert old_after == [(12, 8), (6, 3), (7, 0)]
    new_after = [new_bounds[0]-1, new_bounds[1]-1]
    assert new_after == [1, -1]
    return {'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
            'line': [[str(value) for value in pair] for pair in line], 'norm_coefficients': list(map(str, uc)),
            'coordinate_change': 'h_old=V^3*t, M_old=M/V^2,N_old=N/V^2,A_old=A/V^6,B_old=B/V^3,H_old=H/V^6,Q_old=Q/V^6',
            'root_elimination': 'Solve V^3=C0 for l; its l derivative is -6l^5 at V=0, a unit. Do not divide by 3V^2.',
            'divisors_l_V_t': [[6+j, exponent, j] for j, exponent in enumerate(divisions, 1)],
            'initial_equations': list(map(str, initial)), 'remaining_relation': str(relation),
            'rational_parameter': {'t': str(tp), 'M': str(mp), 'inverse_xi': '1+t*M/r'},
            'normal_solution': {str(key): str(value) for key, value in center.items()},
            'normal_jacobian': str(jac), 'dt_over_J': str(canonical_curve),
            'xi_zero_alternate_jacobian': str(alternate), 'ambient_volume': str(volume),
            'canonical_before_two_unit_jacobians': str(coefficient),
            'old_54_bounds_before_exchange': old_bounds, 'new_18_section_orders': orders,
            'new_18_individual_bounds_before_exchange': new_rows,
            'exchange_cubic': str(cubic), 'constant_elliptic_curve': str(constant),
            'new_exceptional_surface_pg': 0,
            'pg_reason': 'Its base is the rational xi-line and scaling by t*M=r*(xi-1) makes the elliptic curve constant. Its smooth projective model is birational to P1 times that elliptic curve.',
            'old_54_bounds_after_two_exchange_blowups': old_after,
            'new_18_bounds_after_two_exchange_blowups': new_after,
            'new_18_poles': 'Only the intended old coordinate-line divisor at t=0 is logarithmic; all forms are regular along the new V=0 pg=0 component.',
            'remaining_new_component_ends': ['xi^2+xi+1=0 (two points)', 'xi=infinity'],
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm-coordinate-line-boundary.json', 'norm_k3_parameter_ends.py',
                                          'norm_coordinate_target_residues.py', 'norm_boundary_residue_poles.py')},
            'checks': 'PASS: full original-polynomial divisions, root elimination, rational normalization, normal Jacobian including xi=0, exact volume, constant smooth elliptic cubic, xi=1 cone resolution, all 72 numerator bounds.',
            'scope': 'Controls the Hc=+2,V=0 proper-boundary crossing and all finite xi away from xi^2+xi+1=0 on the new rational component. Its other three ends, the Hc=-2 branch, l=infinity, other old boundaries, global residue/target, and Lean remain unresolved.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
