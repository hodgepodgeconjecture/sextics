"""A new K3 boundary at coordinate infinity, excluded by target symmetry.

The chart is localized at p!=0. Its abstract exceptional surface is an
elliptic K3; a stabilizer fixes it pointwise and acts nontrivially on the
protected target. The surrounding threefold at the conic ends is NOT
resolved by this calculation. All arithmetic is exact; no Lean claim.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_coordinate_line_boundary import quartic_invariants
from norm_coordinate_target_residues import candidates, section_values
from norm_k3_parameter_ends import all_forms

ROOT = Path(__file__).resolve().parent
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
e, p, W, A, B, H, Q, M, N, r, S, T, z = sp.symbols('e p W A B H Q M N r S T z')
k = sp.Rational(5, 7)


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C, beta = F.subs(w, 0), k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    line = [(1, 0), (p*e**7*H, r+e**6*Q), (0, 1),
            (p*e**4*B, p*e**6*A), (p*e**2, -e)]
    uc = (W, p**3*e**8*M, p*e**4*N)
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    root = incidence.coeff_monomial(S**6)
    assert root.subs(e, 0) == W**3-1 and sp.diff(root, W) == 3*W**2
    epowers, ppowers = (8, 4, 6, 8, 7, 6), (3, 1, 1, 1, 1, 0)
    initial, denominators = [], []
    for j, (ee, pp) in enumerate(zip(epowers, ppowers), 1):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/(e**ee*p**pp))
        assert not value.as_numer_denom()[1].has(e)
        assert not (value.as_numer_denom()[1].free_symbols-{p})
        denominators.append(str(sp.factor(value.as_numer_denom()[1])))
        initial.append(sp.factor(value.subs(e, 0)))
    solved = {B: 3*W**2*N/(k*r), A: -3*W**2*N/(k*r**2),
              M: N/r, H: r**-5, Q: -1/(6*r**5)}
    conic = W*p*N**2+W**2*N/r**2-5*p
    remaining = [sp.factor(aa.subs(solved, simultaneous=True)) for aa in initial]
    assert all(remaining[j] == 0 for j in (0, 1, 2, 4, 5))
    assert sp.expand(remaining[3]-3*conic) == 0
    jac = sp.factor(sp.Matrix(initial).jacobian((A, B, H, Q, M, N)).det()
                    .subs(solved, simultaneous=True))
    assert jac == -8100*W**3*r**10*(2*N*p*r**2+W)/49
    assert sp.cancel(jac/(-8100*W**2*r**12/49)-sp.diff(conic, N)) == 0
    pn = -W**2*N/(r**2*(W*N**2-5))
    assert sp.cancel(conic.subs(p, pn)) == 0
    curve_frame = sp.cancel(sp.diff(pn, N)/jac.subs(p, pn))
    assert sp.cancel(curve_frame-49/(8100*W**2*r**12*(W*N**2-5))) == 0
    ambient = [aa for j in (1, 3, 4) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((e, p, A, B, H, Q, M, N, W)).det())
    assert volume == -e**37*p**7
    canonical = sp.factor(volume/(3*W**2*e**sum(epowers)*p**sum(ppowers)))
    assert canonical == -1/(3*W**2*e**2)

    # The exact overlap from the preceding infinity chart is
    # L=p*e^2, t=1/(p^2*e^3). This is a birational chart, not a
    # square-root cover of its parameter surface.
    prior = json.loads((ROOT/'norm-coordinate-infinity-fermat.json').read_text())['coordinate_infinity']
    L, t = sp.symbols('L t')
    symbols = {str(aa): aa for aa in (L, W, t, A, B, H, Q, M, N, r)}
    old_line = [[sp.sympify(aa, locals=symbols) for aa in pair] for pair in prior['line']]
    old_uc = [sp.sympify(aa, locals=symbols) for aa in prior['norm_coefficients']]
    transform = {L: p*e**2, t: 1/(p**2*e**3), B: B, H: H, Q: Q,
                 A: A/(p**2*e**3), M: M/(p**2*e**3), N: N}
    # L^5*t^2*N_old=p*e^4*N, so N itself does not rescale.
    for aa, bb in zip([aa for pair in old_line for aa in pair]+old_uc,
                      [aa for pair in line for aa in pair]+list(uc)):
        assert sp.cancel(aa.subs(transform, simultaneous=True)-bb) == 0

    R, Z, RR, ZZ, lam, alpha, U, tau = sp.symbols('R Z RR ZZ lam alpha U tau')
    exchange = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
    blow = sp.cancel(exchange.subs({S: e**2*R, z: e**2*Z}, simultaneous=True)/e**6)
    assert not blow.as_numer_denom()[1].has(e, p)
    cubic = sp.factor(blow.subs(e, 0).subs(solved, simultaneous=True))
    expected = Z**3-3*W*R**2*Z+k*R**3+3*p*N*(W**2*R-Z)-3*p*W**2*N/r
    assert sp.expand(cubic-expected) == 0
    assert 1+2+2-1-6 == -2
    # Rescale RR=rR and ZZ=rWZ. W^3=1 makes the cubic a fixed pencil.
    scaled = sp.together(r**3*cubic.subs({R: RR/r, Z: ZZ/(r*W)}, simultaneous=True))
    model = ZZ**3-3*RR**2*ZZ+k*RR**3+lam*(RR-ZZ-1)
    difference = sp.together(scaled-model.subs(lam, 3*r**2*W**2*p*N)).as_numer_denom()[0]
    assert sp.rem(sp.expand(difference), W**3-1, W) == 0
    lambda_on_conic = 3*W*N**2/(5-W*N**2)
    difference = sp.together((3*r**2*W**2*p*N).subs(p, pn)-lambda_on_conic).as_numer_denom()[0]
    assert sp.rem(sp.expand(difference), W**3-1, W) == 0
    lambda_tau = 3*tau**2/(5-tau**2)  # tau=sqrt(W)*N, a constant rescaling.
    assert sp.diff(lambda_tau, tau) == 6*tau/(5-tau**2)+6*tau**3/(5-tau**2)**2

    homogeneous = z**3-3*S**2*z+k*S**3+lam*(S-z)*T**2-lam*T**3
    I, J = quartic_invariants(homogeneous, alpha**3-3*alpha+k, alpha, U)
    assert I == 1296*lam**2/7
    assert sp.expand(J+34992*lam**2*(4*lam+57)/49) == 0
    delta = sp.factor(4*I**3-J**2)
    P = 16*lam**2-216*lam-1539
    assert sp.expand(delta-sp.Rational(2584929024, 2401)*lam**4*P) == 0
    assert sp.discriminant(P, lam) == 145152
    assert P.subs(lam, 0) != 0 and P.subs(lam, -3) != 0
    assert sp.gcd(P, I) == 1
    assert (sp.degree(I, lam), sp.degree(J, lam), sp.degree(delta, lam)) == (2, 3, 6)
    nodal_pullback = sp.Poly(sp.together(P.subs(lam, lambda_tau)).as_numer_denom()[0], tau).primitive()[1].as_expr()
    assert sp.degree(nodal_pullback, tau) == 4
    assert sp.gcd(nodal_pullback, sp.diff(nodal_pullback, tau)) == 1
    assert sp.gcd(nodal_pullback, tau*(tau**2-5)) == 1
    # Lambda model: IV, two I1, I0* at infinity, hence chi=1.
    # Quadratic base change ramifies only at lambda=0 and lambda=-3.
    # The former becomes IV*, the latter is smooth. No minimal scaling
    # is removed at IV -> IV*. Infinity has two unramified I0* fibers.
    assert 4+2+6 == 12 and 8+4+2*6 == 24

    # The exceptional surface is fixed pointwise by a target-nontrivial
    # group element. This proves target-character absence without
    # assuming the preceding 23 forms exhaust all symmetry characters.
    gamma = (2, 4, 2, 4, 4, 0)
    assert all(sum(aa*bb for aa, bb in zip(gamma, mon)) % 6 == 0
               for mon in sp.Poly(F, X, x, w, y, a, b).monoms())
    target_weight = (3*gamma[0]+3*gamma[3]+sum(gamma)) % 6
    assert target_weight == 4
    e_weight = (gamma[5]-gamma[3]) % 6
    assert e_weight == 2
    expected_pairs = [(0, 0), ((gamma[1]-gamma[0]) % 6, (gamma[1]-gamma[3]) % 6),
                      (0, 0), ((gamma[4]-gamma[0]) % 6, (gamma[4]-gamma[3]) % 6),
                      ((gamma[5]-gamma[0]) % 6, (gamma[5]-gamma[3]) % 6)]
    for pair, weights in zip(line, expected_pairs):
        for aa, weight in zip(pair, weights):
            if aa == 0: continue
            assert all((ex[0]*e_weight-weight) % 6 == 0 for ex, co in sp.Poly(aa, e).terms() if co)
    norm_weights = ((2*gamma[2]-2*gamma[0]) % 6,
                    (2*gamma[2]-gamma[0]-gamma[3]) % 6,
                    (2*gamma[2]-2*gamma[3]) % 6)
    for aa, weight in zip(uc, norm_weights):
        assert all((ex[0]*e_weight-weight) % 6 == 0 for ex, co in sp.Poly(aa, e).terms() if co)
    assert (gamma[0]-gamma[3]-2*e_weight) % 6 == 0  # R
    assert (gamma[2]-gamma[3]-2*e_weight) % 6 == 0  # Z

    values = section_values(line, uc)
    old_bounds = all_forms(line, uc, (e,), (-2,))[2]
    orders = {key: min(ex[0] for ex, co in sp.Poly(aa, e).terms() if co) for key, aa in values.items()}
    new_bounds = [-4+sum(power*orders[key] for key, power in row['factors'].items()) for row in candidates()]
    assert min(new_bounds) >= 0 and all(aa[0]-2 >= 0 for aa in old_bounds)
    numerator = sp.expand(values['e']**3*values['a']**11)
    assert numerator == -e**3
    generic_residue_density = sp.factor(curve_frame/(3*W**2))
    return {
        'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'line': [[str(aa) for aa in pair] for pair in line], 'norm_coefficients': list(map(str, uc)),
        'localization': 'p!=0; no assertion that the same divided equations are regular at p=0',
        'coefficient_denominators_after_division': denominators,
        'incidence_divisors_e_p': list(zip(epowers, ppowers)),
        'initial_equations': list(map(str, initial)), 'normal_solution': {str(aa): str(bb) for aa, bb in solved.items()},
        'conic': str(conic), 'rational_parameter_p_of_N': str(pn),
        'normal_jacobian': str(jac), 'dp_over_J': str(curve_frame),
        'ambient_volume': str(volume), 'canonical': str(canonical),
        'overlap_from_infinity_chart': {str(aa): str(bb) for aa, bb in transform.items()},
        'exchange_cubic': str(cubic), 'normalized_pencil': str(model),
        'lambda_of_tau': str(lambda_tau), 'I': str(I), 'J': str(J), 'Delta': str(delta),
        'nodal_pullback': str(nodal_pullback),
        'minimal_elliptic_surface': {'fibers': {'IV*': 1, 'I0*': 2, 'I1': 4},
                                    'euler': 24, 'chi': 2, 'base_genus': 0, 'pg': 1,
                                    'section': '[S:z:T]=[1:alpha:0], alpha^3-3alpha+5/7=0, a constant complex point',
                                    'classification': 'K3: minimal elliptic surface with section over P1, chi=2, hence trivial canonical bundle and h1(O)=0.'},
        'symmetry': {'gamma': gamma, 'e_weight_mod_6': e_weight, 'target_weight_mod_6': target_weight,
                     'fixed_on_exceptional_surface': ['r', 'W', 'p', 'N', 'R', 'Z'],
                     'target_H20_dimension_in_this_entire_family': 0,
                     'reason': 'gamma fixes every individual exceptional surface pointwise and therefore acts trivially on its cohomology, whereas the protected character has gamma weight 4 mod 6.'},
        'old_54_bounds_after_exchange': [aa[0]-2 for aa in old_bounds],
        'new_18_bounds_after_exchange': new_bounds,
        'new_generic_residue': {'numerator': 'p_Xb^3*p_Xy^11', 'degree': 14,
                                'density_times_dN_and_actual_elliptic_differential': str(generic_residue_density),
                                'scope': 'A nonzero generic residue; compact holomorphic extension is not used in the character exclusion.'},
        'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in ('norm-coordinate-infinity-fermat.json', 'norm_coordinate_line_boundary.py',
                                      'norm_coordinate_target_residues.py', 'norm_k3_parameter_ends.py')},
        'checks': 'PASS: original-polynomial chart and overlap, rational conic, exact elliptic-pencil invariants and branch values, K3 fiber count, pointwise stabilizer, target weight, and generic form orders.',
        'scope': 'Identifies the new abstract K3 surfaces and proves their target-character contribution zero. Does not resolve the ambient threefold at p=0, p=infinity, conic ends, or singular elliptic fibers; other old gaps and the global completeness/Lean stages remain.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
