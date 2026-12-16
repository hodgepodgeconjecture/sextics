"""Exact endpoint charts for the coordinate-infinity K3 boundary.

This closes the local attachments of this identified K3 family, not the
global norm-line boundary classification or HasCertificate. The source
checks polynomial identities; the accompanying note supplies the geometry.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
e, p, v, W, r, d, A, B, H, Q, M, N, S, T, z, R, Z = sp.symbols(
    'e p v W r d A B H Q M N S T z R Z')
k = sp.Rational(5, 7)


def main():
    target = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(target.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C, beta = F.subs(w, 0), k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    old = json.loads((ROOT/'norm-coordinate-infinity-k3.json').read_text())
    symbols = {str(t): t for t in (e, p, v, W, r, d, A, B, H, Q, M, N)}
    old_line = [[sp.sympify(t, locals=symbols) for t in row] for row in old['line']]
    old_uc = [sp.sympify(t, locals=symbols) for t in old['norm_coefficients']]

    def flattened(line, uc):
        return [sp.sympify(t) for row in line for t in row]+list(uc)

    def overlap(line, uc, transform, source_line=old_line, source_uc=old_uc):
        for f, g in zip(flattened(source_line, source_uc), flattened(line, uc)):
            assert sp.cancel(f.subs(transform, simultaneous=True)-g) == 0

    def chart(line, uc, variables, powers, unknowns, solved, conic,
              jac_expected, scale, cubic_expected, free_d=False):
        lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
        u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
        incidence = u**3-C.subs(lm)
        if not free_d:
            incidence += (r**6+1)*T**6
        ip = sp.Poly(sp.expand(incidence), S, T)
        root = ip.coeff_monomial(S**6)
        assert root.subs(e, 0) == W**3-1
        assert sp.diff(root, W) == 3*W**2
        equations, initial = [], []
        for j, exponents in enumerate(powers, 1):
            divisor = sp.prod(t**n for t, n in zip(variables, exponents))
            equation = sp.cancel(ip.coeff_monomial(S**(6-j)*T**j)/divisor)
            if free_d and j == 6:
                equation = -equation
            assert not equation.as_numer_denom()[1].free_symbols
            equations.append(equation)
            initial.append(sp.factor(equation.subs(e, 0)))
        ss = {d: r} if free_d else {}
        residuals = [sp.factor(f.subs(solved, simultaneous=True).subs(ss)) for f in initial]
        assert all(residuals[j] == 0 for j in (0, 1, 2, 4))
        assert sp.cancel(residuals[3]-3*conic) == 0
        if free_d:
            assert sp.expand(residuals[5]-(r**6+1)) == 0
        else:
            assert residuals[5] == 0
        jac = sp.factor(sp.Matrix(initial).jacobian(unknowns).det()
                        .subs(solved, simultaneous=True).subs(ss))
        assert sp.cancel(jac-jac_expected) == 0
        raw = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
        blow = sp.cancel(raw.subs({S: scale*R, z: scale*Z}, simultaneous=True)/scale**3)
        assert not blow.as_numer_denom()[1].free_symbols
        cubic = sp.factor(blow.subs(e, 0).subs(solved, simultaneous=True).subs(ss))
        assert sp.expand(cubic-cubic_expected) == 0
        report = {
            'line': [[str(t) for t in row] for row in line],
            'norm_coefficients': list(map(str, uc)),
            'variables_for_divisions': list(map(str, variables)),
            'incidence_divisors': powers,
            'initial_equations': list(map(str, initial)),
            'normal_solution': {str(t): str(f) for t, f in solved.items()},
            'conic': str(conic), 'normal_jacobian': str(jac),
            'exchange_scale_S_and_z': str(scale), 'exchange_cubic': str(cubic),
            'full_divided_equations_polynomial': True,
            'full_exchange_transform_polynomial': True,
        }
        return report, equations, blow

    f0 = Z**3-3*W*R**2*Z+k*R**3
    common = {B: 3*W**2*N/(k*r), A: -3*W**2*N/(k*r**2),
              M: N/r, H: r**-5, Q: -1/(6*r**5)}

    # N=0, p=0: keep the exact Fermat root d, rather than dividing
    # (d-r) by e^6 and then illegally extending through p=0.
    zero_line = [(1, 0), (p*e**7*H, d), (0, 1),
                 (p**2*e**4*B, p**2*e**6*A), (p*e**2, -e)]
    zero_uc = (W, p**3*e**8*M, p**2*e**4*N)
    zero_sol = {B: 3*W**2*N/(k*d), A: -3*W**2*N/(k*d**2),
                M: p*N/d, H: d**-5}
    zero_g = W*p**2*N**2+W**2*N/r**2-5
    zero_j = 8100*W**3*r**10*(2*N*p**2*r**2+W)/49
    zero_cubic = f0+3*p**2*N*(W**2*R-Z)-3*p**2*W**2*N/r
    zero, zero_eqs, zero_blow = chart(
        zero_line, zero_uc, (e, p), ((8, 3), (4, 2), (6, 2), (8, 2), (7, 1), (0, 0)),
        (A, B, H, M, N, d), zero_sol, zero_g, zero_j, e**2, zero_cubic, free_d=True)
    overlap(zero_line, zero_uc, {B: p*B, A: p*A, N: p*N, Q: (d-r)/e**6})
    zero_n = 5*r**2/W**2
    assert zero_g.subs({p: 0, N: zero_n}) == 0
    assert zero_j.subs(p, 0) == 8100*W**4*r**10/49
    # Compute the normal solution along the WHOLE p=0 center, not
    # just its e=0 value. Reduction uses d^6+1+e^6=0 and W^3=1.
    center = {p: 0, H: d**-5, A: 15/(k*d**6), B: -15/(k*d**5),
              N: -5/(W**2*d**4), M: -5*e**3/(W**2*d**10)}
    for equation in zero_eqs:
        numerator = sp.cancel(equation.subs(center, simultaneous=True)).as_numer_denom()[0]
        numerator = sp.rem(sp.rem(sp.expand(numerator), d**6+1+e**6, d), W**3-1, W)
        assert sp.expand(numerator) == 0
    # The constant exchange coefficient at p^2 is a unit; all other
    # terms have larger (p,R,Z)-weight than six for weights (3,2,2).
    weighted = sp.Poly(zero_blow, p, R, Z)
    assert min(3*ex[0]+2*ex[1]+2*ex[2] for ex, co in weighted.terms()) == 6
    leading = sp.expand(sum(co*p**ex[0]*R**ex[1]*Z**ex[2]
                            for ex, co in weighted.terms()
                            if 3*ex[0]+2*ex[1]+2*ex[2] == 6))
    leading = sp.factor(leading.subs({A: center[A]}, simultaneous=True))
    assert sp.expand(leading-(f0+15*p**2/d**5)) == 0
    binary_disc = sp.rem(sp.discriminant(Z**3-3*W*Z+k, Z), W**3-1, W)
    assert binary_disc == 27*(4-k**2) != 0
    zero.update({'end_N': str(zero_n), 'center_d_relation': 'd^6+1+e^6=0',
                 'center_solution': {str(t): str(f) for t, f in center.items()},
                 'D4_weighted_leading': str(leading), 'D4_weights_p_R_Z': [3, 2, 2],
                 'D4_binary_discriminant': str(binary_disc),
                 'geometric_result': 'Smooth norm base at the endpoint; transverse D4 in the exchange. Resolving its four rational exceptional curves gives ruled surfaces, hence pg=0.'})

    # p=infinity (WN^2=5): a double cover of the normal base.
    # A and M MUST be rescaled as well; omitting this produces a
    # spurious v^2 in the Jacobian and is not a valid endpoint chart.
    inf_line = [(1, 0), (v**5*e**7*H, r+v**6*e**6*Q), (0, 1),
                (v**2*e**4*B, v**3*e**6*A), (e**2, -v*e)]
    inf_uc = (W, v*e**8*M, v**2*e**4*N)
    inf_sol = dict(common)
    inf_sol.update({A: v*common[A], M: v*N/r})
    inf_g = W*N**2+W**2*v**2*N/r**2-5
    inf_j = -8100*W**3*r**10*(2*N*r**2+W*v**2)/49
    inf_cubic = f0+3*N*(W**2*R-Z)-3*v*W**2*N/r
    infinity, _, _ = chart(
        inf_line, inf_uc, (e, v), ((8, 1), (4, 2), (6, 3), (8, 4), (7, 5), (6, 6)),
        (A, B, H, Q, M, N), inf_sol, inf_g, inf_j, v*e**2, inf_cubic)
    overlap(inf_line, inf_uc, {p: v**-2, e: v*e, A: A/v, M: M/v})
    assert inf_j.subs(v, 0) == -16200*N*W**3*r**12/49
    involution = {e: -e, v: -v, A: -A, M: -M}
    for f in flattened(inf_line, inf_uc):
        assert sp.expand(f.subs(involution, simultaneous=True)-f) == 0
    assert sp.expand(inf_cubic.subs({v: -v, R: -R, Z: -Z}, simultaneous=True)+inf_cubic) == 0
    elliptic = sp.expand(inf_cubic.subs(v, 0))
    # The central cubic is smooth: q-derivative forces Z=W^2 R;
    # then the cubic is (k-2)R^3, with nonzero Z-derivative at R=Z=0.
    assert sp.rem(sp.expand(elliptic.subs(Z, W**2*R)), W**3-1, W) == (k-2)*R**3
    assert sp.diff(elliptic, Z).subs({R: 0, Z: 0}) == -3*N
    infinity.update({'cover_to_core': 'p_old=v^-2, e_old=v*e, A_old=A/v, M_old=M/v',
                     'central_elliptic_curve': str(elliptic),
                     'quotient_action': '(e,v,R,Z,A,M)->(-e,-v,-R,-Z,-A,-M)',
                     'geometric_result': 'Smooth covering threefold along the complete elliptic curve. Four quotient points have type 1/2(1,1,1), resolved with rational exceptional surfaces. No new target H20.'})

    # N=infinity,p=0: the higher term requires p_old ~ e_old^3.
    tail_line = [(1, 0), (e**10*H, r+e**6*Q), (0, 1),
                 (e**4*B, e**6*A), (p*e**5, -e)]
    tail_uc = (W, e**14*M, e**4*N)
    tail_g = W*N**2+W**2*N/r**2
    tail_sol = dict(common)
    tail_sol.update({H: p/r**5, M: N*(p/r**5+p**2)/r})
    tail_j = -8100*W**3*r**10*(2*N*r**2+W)/49
    tail_cubic = f0+3*N*(W**2*R-Z)-3*W**2*N/r
    tail, _, _ = chart(
        tail_line, tail_uc, (e,), ((14,), (4,), (6,), (8,), (10,), (6,)),
        (A, B, H, Q, M, N), tail_sol, tail_g, tail_j, e**2, tail_cubic)
    overlap(tail_line, tail_uc, {p: p*e**3, A: A/(p*e**3), B: B/(p*e**3),
                                N: N/(p*e**3), H: H/p, M: M/(p**3*e**3)})
    end_n = -W/r**2
    assert sp.cancel(tail_g.subs(N, end_n)) == 0
    assert sp.cancel(tail_j.subs(N, end_n)-8100*W**4*r**10/49) == 0
    tail.update({'branch': 'N=-W/r^2, not the other root N=0',
                 'geometric_result': 'The nonzero branch is norm-smooth for every finite p. Its new exceptional surface is birational to the fixed smooth lambda=-3 elliptic curve times P1, hence pg=0.'})

    # The second chart completes the new rational tail at p=infinity.
    bridge_line = [(1, 0), (e**7*p**10*H, r+e**6*p**6*Q), (0, 1),
                   (e**4*p**4*B, e**6*p**6*A), (e**2*p**5, -e*p)]
    bridge_uc = (W, e**8*p**14*M, e**4*p**4*N)
    bridge_g = W*N**2+W**2*N/r**2-5*p**6
    bridge, _, _ = chart(
        bridge_line, bridge_uc, (e, p), ((8, 14), (4, 4), (6, 6), (8, 8), (7, 10), (6, 6)),
        (A, B, H, Q, M, N), common, bridge_g, tail_j, e**2*p**2, tail_cubic)
    overlap(bridge_line, bridge_uc, {p: p**3, e: e*p, A: A/p**3,
                                    B: B/p**3, N: N/p**3, M: M/p**3})
    overlap(bridge_line, bridge_uc, {p: e**-3, e: e*p, H: H/e**3, M: M/e**6},
            source_line=tail_line, source_uc=tail_uc)
    assert sp.cancel(bridge_g.subs({p: 0, N: end_n})) == 0
    # mu_3 weights: e=-1,p=1, all normal variables and fiber R,Z fixed.
    for f in flattened(bridge_line, bridge_uc):
        assert all((ex[1]-ex[0]) % 3 == 0 for ex, co in sp.Poly(f, e, p).terms())
    bridge.update({'cover_to_core': 'p_old=p^3, e_old=e*p, (A,B,N,M)_old=(A,B,N,M)/p^3',
                   'cover_to_tail': 'e_tail=e*p, p_tail=e^-3, H_tail=H/e^3, M_tail=M/e^6',
                   'quotient_action': '(e,p,R,Z)->(zeta^-1*e,zeta*p,R,Z)',
                   'geometric_result': 'Smooth covering threefold at e=p=0 on N=-W/r^2. The quotient is transverse A2 along the fixed smooth elliptic curve; its resolution adds two ruled surfaces with pg=0.'})

    # Finite singular fibers of the core: lambda is an etale parameter,
    # and no singular cubic point has d(f)/d(lambda)=0.
    lam, tau = sp.symbols('lam tau')
    pencil = Z**3-3*R**2*Z+k*R**3+lam*(R-Z-1)
    base_cubic = sp.expand(pencil.subs(Z, R-1))
    assert base_cubic == (k-2)*R**3+3*R-1
    resultant = sp.resultant(base_cubic, sp.diff(base_cubic, R), R)
    assert resultant == sp.Rational(41553, 343)
    lambda_n = 3*W*N**2/(5-W*N**2)
    assert sp.cancel(sp.diff(lambda_n, N)-30*W*N/(5-W*N**2)**2) == 0
    discriminant_factor = 16*lam**2-216*lam-1539
    assert discriminant_factor.subs(lam, -3) == -747
    nodes = sp.Poly(sp.together(discriminant_factor.subs(lam, 3*tau**2/(5-tau**2)))
                    .as_numer_denom()[0], tau).primitive()[1].as_expr()
    assert sp.degree(nodes, tau) == 4
    assert sp.gcd(nodes, sp.diff(nodes, tau)) == 1
    assert sp.gcd(nodes, tau*(tau**2-5)) == 1

    # The target-nontrivial stabilizer remains visible in every chart.
    gamma = (2, 4, 2, 4, 4, 0)
    target_weight = (3*gamma[0]+3*gamma[3]+sum(gamma)) % 6
    assert target_weight == 4
    expected_line_weights = ((0, 0), (2, 0), (0, 0), (2, 0), (4, 2))
    expected_norm_weights = (0, 4, 2)
    for line, uc in ((zero_line, zero_uc), (inf_line, inf_uc),
                     (tail_line, tail_uc), (bridge_line, bridge_uc)):
        for pair, ww in zip(line, expected_line_weights):
            for f, weight in zip(pair, ww):
                if f == 0:
                    continue
                assert all((2*ex[0]-weight) % 6 == 0 for ex, co in sp.Poly(f, e).terms())
        for f, weight in zip(uc, expected_norm_weights):
            assert all((2*ex[0]-weight) % 6 == 0 for ex, co in sp.Poly(f, e).terms())

    return {
        'protected_target_sha256': hashlib.sha256(target.read_bytes()).hexdigest(),
        'N_zero': zero, 'p_infinity': infinity, 'N_infinity_tail': tail,
        'N_infinity_bridge': bridge,
        'finite_nodal_fibers': {'pencil': str(pencil), 'base_cubic': str(base_cubic),
                                'base_cubic_resultant': str(resultant),
                                'lambda_derivative': str(sp.factor(sp.diff(lambda_n, N))),
                                'four_nodal_parameters': str(nodes),
                                'result': 'All four I1 fibers lie in the smooth total exceptional surface, hence in the smooth ambient threefold model.'},
        'symmetry': {'gamma': gamma, 'target_weight_mod_6': target_weight,
                     'e_weight_mod_6': 2, 'R_Z_and_curve_parameters_weight': 0,
                     'existing_K3_target_H20': 0,
                     'additional_exceptional_surfaces': 'ruled or rational, hence target H20 zero'},
        'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in ('norm-coordinate-infinity-k3.json',)},
        'checks': 'PASS: all four original-polynomial charts, every denominator division, five exact overlaps, normal Jacobians, the full D4 center, quotient actions, finite-node smoothness and protected character.',
        'scope': 'Closes the displayed coordinate-infinity K3 attachments on local birational models, up to the explicitly described rational/ruled quotient and D4 resolutions. Does not classify the whole norm-line boundary, the other special Fermat points, or establish HasCertificate. No Lean claim.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:
            handle.write(encoded)
    print(encoded, end='')
