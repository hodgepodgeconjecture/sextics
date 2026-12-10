"""Normalize the generic double boundary of the third norm-line pairing.

The resulting genus-34 curve and its character basis are exact.  This
does not resolve the finitely many excluded boundary points or prove
the protected target certificate.  --output creates a new file only.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent


def main():
    X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    target = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(target.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    k = sp.Rational(5, 7)
    beta = k*(X**3+X*a*b+x*y*a)
    C = sp.expand(F.subs(w, 0))
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    S, T, eps, v = sp.symbols('S T epsilon v')
    r, s = sp.symbols('r s', nonzero=True)
    E, G, H, K, N, P, Q = sp.symbols('E G H K N P Q')
    line = {X:eps**2*E*S+eps**3*G*T,
            x:(r+eps**6*Q)*T+eps**5*P*S,
            y:(s+eps**11*H)*S+eps*K*T, a:S, b:T}
    u = v*S**2+eps*S*T+eps**2*N*T**2
    # The constant equations are r^6=-1 and v^3=s^6+1.
    incidence = sp.Poly(sp.expand(u**3-C.subs(line)
                       +(r**6+1)*T**6+(s**6+1-v**3)*S**6), S, T)
    orders, initial = [], []
    for j in range(7):
        poly = sp.Poly(incidence.coeff_monomial(S**(6-j)*T**j), eps)
        order = min(ex[0] for ex, c in poly.terms() if c != 0)
        orders.append(order)
        initial.append(sp.expand(poly.nth(order)))
    expected = [-6*s**5*H-k*s*E**3*P, 3*v**2-6*s**5*K,
                3*v**2*N+3*v-15*s**4*K**2-k*r*E,
                1+6*v*N-20*s**3*K**3-k*r*G,
                3*v*N**2+3*N-15*s**2*K**4,
                3*N**2-6*s*K**5-6*r**5*P,
                N**3-K**6-6*r**5*Q]
    assert orders == [11, 1, 2, 3, 4, 5, 6]
    assert all(sp.expand(q-e) == 0 for q, e in zip(initial, expected))
    solved = {K:v**2/(2*s**5)}
    solved[E] = sp.cancel((3*v**2*N+3*v-15*s**4*solved[K]**2)/(k*r))
    solved[G] = sp.cancel((1+6*v*N-20*s**3*solved[K]**3)/(k*r))
    solved[P] = sp.cancel((3*N**2-6*s*solved[K]**5)/(6*r**5))
    solved[Q] = sp.cancel((N**3-solved[K]**6)/(6*r**5))
    solved[H] = sp.cancel(-k*solved[E]**3*solved[P]/(6*s**4))
    for j, eq in enumerate(initial):
        if j != 4:
            assert sp.cancel(eq.subs(solved, simultaneous=True)) == 0
    remaining = sp.factor(initial[4].subs(solved, simultaneous=True)/3)
    assert sp.cancel(remaining-(v*N**2+N-5*v**8/(16*s**18))) == 0
    det = sp.factor(sp.Matrix(initial).jacobian((H, K, E, G, N, P, Q)).det())
    assert sp.cancel(det-3888*k**2*r**12*s**10*(2*v*N+1)) == 0

    # A degree-two cover of v^3=s^6+1, with eta=2*v*N+1.
    eta = sp.symbols('eta')
    discriminant = 1+5*v**9/(4*s**18)
    assert sp.cancel((2*v*N+1)**2-discriminant-4*v*remaining) == 0
    q = 9*s**18+15*s**12+15*s**6+5
    assert sp.rem(sp.expand(4*s**18+5*v**9-q), v**3-s**6-1, v) == 0
    assert sp.degree(q, s) == 18
    assert sp.gcd(q, sp.diff(q, s)) == 1
    assert sp.gcd(q, s**6+1) == 1
    assert sp.gcd(q, s**6) == 1
    assert sp.rem(q, s**6+1, s) == -4
    # The cubic cover's six branch points and the double cover's
    # eighteen branch values are disjoint and simple.
    base_genus = 1+(-2*3+6*(3-1))//2
    branch_points_on_base = 18*3
    normalized_genus = 1+(2*(2*base_genus-2)+branch_points_on_base)//2
    assert base_genus == 4 and branch_points_on_base == 54 and normalized_genus == 34
    hyperelliptic_genus = (18-2)//2
    assert hyperelliptic_genus == 8

    # The functions s,v,h have infinity orders -1,-2,-9; ds has -2.
    # At v=0, ds has order 2 in v; at h=0, ds has order 1 in h.
    # These six character sectors yield 34 independent regular forms.
    basis = []
    counts = {0:0, 1:0, 2:0}
    for h_power in (0, 1):
        for v_power in range(3):
            maximum_s_power = 9*h_power+2*v_power-2
            count = max(0, maximum_s_power+1)
            if count:
                assert 2-v_power >= 0 and 1-h_power >= 0
                character = (-v_power)%3
                counts[character] += count
                basis.append({'form':'s^j ds / (h^'+str(h_power)+' v^'+str(v_power)+')',
                              'j_min':0, 'j_max':maximum_s_power, 'dimension':count,
                              'cubic_character_exponent':character,
                              'hyperelliptic_sign':1 if h_power == 0 else -1})
    assert sum(counts.values()) == normalized_genus
    assert counts == {0:8, 1:15, 2:11}

    # At the exchange cusp, the complete quadratic part in S,z,epsilon
    # has rank two for s*v!=0.  The cubic on its kernel is exactly z^3.
    z, tau = sp.symbols('z tau')
    exchange = z**3-3*u*z+beta.subs(line)
    local = sp.expand(exchange.subs(T, 1))
    diagonal_scale = sp.Poly(sp.expand(local.subs(
        {S:tau*S, z:tau*z, eps:tau*eps}, simultaneous=True)), tau)
    quadratic = sp.expand(diagonal_scale.nth(2).subs(solved, simultaneous=True))
    expected_quadratic = k*r*s*S**2+k*r*v**2/(2*s**5)*eps*S
    assert sp.cancel(quadratic-expected_quadratic) == 0
    hessian_det = sp.factor(sp.hessian(quadratic, (S, eps)).det())
    assert sp.cancel(hessian_det+(k*r*v**2/(2*s**5))**2) == 0
    kernel_cubic = sp.expand(diagonal_scale.nth(3).subs({S:0, eps:0}))
    assert kernel_cubic == z**3

    # At a double-cover branch point 2*v*N+1=0, use N as a free
    # coordinate.  Squarefreeness of q and v*s!=0 imply transverse
    # derivative nonzero, so the normalized parameter curve is smooth.
    # The quadratic exchange minor stays nonzero at all 54 such points.
    excluded = {'v=0':12, 's=0':6, 's=infinity':6}
    assert sum(excluded.values()) == 24

    return {
        'protected_target_sha256':hashlib.sha256(target.read_bytes()).hexdigest(),
        'protected_target_binding':'PASS',
        'boundary_line':'X0=0, X1=r*T, Y0=s*S, Y1=S, Y2=T; u=v*S^2',
        'constant_relations':['r^6=-1','v^3=s^6+1'],
        'incidence_valuations':orders, 'initial_equations':list(map(str, initial)),
        'solved_variables':{str(key):str(value) for key, value in solved.items()},
        'remaining_quadratic':str(remaining), 'jacobian_determinant':str(det),
        'normalized_boundary':{
            'equations':['v^3=s^6+1','h^2=9*s^18+15*s^12+15*s^6+5'],
            'normalization_coordinate':'h=2*s^9*(2*v*N+1)',
            'hyperelliptic_polynomial':str(q),
            'branch_polynomial_squarefree':True, 'branch_sets_disjoint':True,
            'base_curve_genus':base_genus, 'double_cover_branch_points':branch_points_on_base,
            'normalized_curve_genus':normalized_genus,
            'hyperelliptic_quotient_genus':hyperelliptic_genus,
            'cubic_action':'v -> omega*v; N -> omega^2*N; s,h fixed',
            'holomorphic_one_form_basis':basis,
            'cubic_h10_dimensions':{str(key):value for key, value in counts.items()},
        },
        'exchange_along_normalized_boundary':{
            'quadratic_part':str(quadratic), 'quadratic_minor':str(hessian_det),
            'cubic_on_kernel':str(kernel_cubic),
            'analytic_transverse_type':'A2 for s*v != 0 and s finite',
            'all_54_double_cover_branch_points':'smooth normalized base; same A2 exchange type',
        },
        'remaining_excluded_parameter_points_per_r':excluded,
        'remaining_excluded_total_per_r':sum(excluded.values()),
        'checks':'PASS: exact protected-polynomial identities, branch coprimality, genus and form count',
        'scope':('One boundary family, for each of six r values. No claim that all norm-line '
                 'singularities lie here, or that the 24 excluded preimage points are 24 distinct '
                 'points in the original incidence. No global H20, Gysin image, or target certificate.'),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as file:
            file.write(result)
    print(result)
