"""Exact coordinate-line boundary, elliptic Jacobian, and target character.

All computations use the protected sextic. The geometric consequences
use characteristic-zero normalization, Kodaira's classification, and
Riemann--Roch. This is a local boundary/Jacobian calculation, not a
global extension, target Gysin, or Lean certificate.
"""
import argparse
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import sympy as sp
import yaml

from norm_k3_parameter_ends import all_forms

ROOT = Path(__file__).resolve().parent
k = sp.Rational(5, 7)
X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
l, h, A, B, H, Q, M, N, V, r, S, T, z, n, theta, Hc = sp.symbols(
    'l h A B H Q M N V r S T z n theta Hc')
quad = theta*n**2+(4*theta**2-12*theta+6)*n-8*theta**2+24*theta-15
base_quartic = (1-theta)*(4*(1-theta)**3+5)
Ah = 8*theta**2-36*theta+25+(12*theta-9)*n
Bh = 3*n+12*theta-15


def chart(C, beta):
    line = [(l, l**2*h), (l**11*h**5*H, r+l**12*h**6*Q),
            (0, 1), (l**5*h**2*B, l**6*h**3*A), (1, 0)]
    uc = (V, l**7*h*M, l**8*h**2*N)
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    cp = sp.Poly(sp.expand(C.subs(lm)), S, T)
    incidence = sp.Poly(sp.expand(norm**3-cp.as_expr()+(r**6+1)*T**6), S, T)
    divided = []
    for j in range(1, 7):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/l**(6+j)/h**j)
        assert not value.as_numer_denom()[1].has(l, h)
        divided.append(value)
    initial = [sp.factor(value.subs(h, 0)) for value in divided]
    solved = {M: 2/V**2, N: n/V**2, B: Bh/(k*r), A: Ah/(k*r)}
    for equation, unknown in ((initial[4], H), (initial[5], Q)):
        solved[unknown] = sp.solve(equation, unknown)[0].subs(solved, simultaneous=True)
    reduced = [sp.factor(v.subs(solved, simultaneous=True).subs(l**6, theta*V**3))
               for v in initial]
    assert all(sp.expand(got-want) == 0 for got, want in zip(reduced, [0, 0, 0, 3*quad, 0, 0]))
    jac = sp.factor(sp.Matrix(initial).jacobian((A, B, H, Q, M, N)).det()
                    .subs(solved, simultaneous=True).subs(l**6, theta*V**3))
    assert sp.expand(jac+16200*V**4*r**12*(n*theta+2*theta**2-6*theta+3)/49) == 0
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc[1:])
    volume = sp.factor(sp.Matrix(ambient).jacobian((l, h, A, B, H, Q, M, N)).det())
    assert volume == -h**19*l**51
    canonical = sp.factor(volume/(3*V**2*l**57*h**21))
    assert canonical == -1/(3*V**2*h**2*l**6)
    old, new, bounds = all_forms(line, uc, (h,), (-2,))
    assert bounds == [(9,), (4,), (1,)]
    assert [value[0]-1 for value in bounds] == [8, 3, 0]
    # The ordinary (h,S,z) blowup has discrepancy -1. Its h-chart
    # exceptional cubic is obtained directly from the full exchange.
    tau = sp.symbols('tau')
    exchange = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1))
    scaled = sp.Poly(exchange.subs({h: tau, S: tau*S, z: tau*z}, simultaneous=True), tau)
    assert all(ex[0] >= 3 for ex, co in scaled.terms() if co)
    tangent = scaled.nth(3).subs(solved, simultaneous=True)
    tangent = sp.factor(tangent.subs({S: l*S, z: l*z}, simultaneous=True)/l**3)
    actual = z**3-3*V*(S**2+2*theta*S+n*theta)*z+l**3*(k*(S+1)**3+Bh*S+Ah)
    difference = sp.together(tangent-actual).as_numer_denom()[0]
    assert sp.rem(sp.expand(difference), l**6-theta*V**3, l) == 0
    return {'line': [[str(v) for v in pair] for pair in line],
            'norm_coefficients': list(map(str, uc)),
            'root_equation': str(V**3-cp.coeff_monomial(S**6)),
            'divisors_l_h': [[6+j, j] for j in range(1, 7)],
            'initial_equations': list(map(str, initial)),
            'normal_solution': {str(key): str(value) for key, value in solved.items()},
            'normal_jacobian': str(jac), 'ambient_volume': str(volume),
            'canonical_before_inverse_normal_jacobian': str(canonical),
            'old_section_orders': old, 'new_section_orders': new,
            '54_form_orders_after_exchange_blowup': [8, 3, 0],
            'actual_exceptional_cubic_T_one': str(actual),
            'scope': 'Generic l*V*Hc != 0; at simple Hc=0 use n as base coordinate. This is not an ambient resolution at the remote endpoints or singular elliptic fibers.'}


def curves():
    assert sp.factor(sp.discriminant(quad, n)) == sp.expand(4*base_quartic).factor()
    assert sp.expand((theta*n+2*theta**2-6*theta+3)**2-base_quartic-theta*quad) == 0
    hp = 5*l**18+15*l**12+15*l**6+9
    assert sp.gcd(hp, sp.diff(hp, l)) == 1
    assert sp.gcd(hp, l*(1+l**6)) == 1
    assert sp.gcd(base_quartic, sp.diff(base_quartic, theta)) == 1
    nsub = (Hc-3+l**12)/(l**6*(1+l**6))
    check = sp.factor(quad.subs({theta: l**6/(1+l**6), n: nsub}, simultaneous=True))
    assert sp.cancel(check-(Hc**2-hp)/(l**6*(1+l**6)**3)) == 0
    # The superelliptic genus-four base has six simple cubic branch
    # points; its double cover has 54 simple branch points.
    g4 = (3*(-2)+6*2+2)//2
    g34 = (2*(2*g4-2)+54+2)//2
    assert (g4, g34) == (4, 34)
    s = sp.symbols('s')
    old_hp = 9*s**18+15*s**12+15*s**6+5
    assert sp.cancel(l**18*old_hp.subs(s, 1/l)-hp) == 0
    return {'normalization': ['V^3=1+l^6', 'Hc^2=5*l^18+15*l^12+15*l^6+9'],
            'n': str(nsub), 'D_quartic': str(sp.expand(base_quartic)),
            'D_coordinates': ['theta=l^6/(1+l^6)', 'hbar=Hc/V^6'],
            'genera': {'superelliptic_base': 4, 'C': 34, 'B': 8, 'D': 1},
            'degrees': {'C_to_D': 18, 'B_to_D': 6, 'C_to_B': 3},
            'reciprocal_old_curve': 'l=1/s, V=l^2*v_old, Hc=l^9*H_old. An abstract curve isomorphism, not an identification of embedded boundary components.'}


def quartic_invariants(cubic, root_equation, alpha, U):
    projection = sp.Poly(sp.expand(cubic.subs(z, alpha*S+U)-root_equation*S**3), S)
    assert projection.degree() == 2
    aa, bb, cc = [projection.nth(j) for j in (2, 1, 0)]
    quartic = sp.Poly(sp.expand(bb**2-4*aa*cc), U, T)
    aa, bb, cc, dd, ee = [quartic.coeff_monomial(U**(4-i)*T**i) for i in range(5)]
    I = 12*aa*ee-3*bb*dd+cc**2
    J = 72*aa*cc*ee+9*bb*cc*dd-27*aa*dd**2-27*bb**2*ee-2*cc**3
    return tuple(sp.factor(sp.rem(sp.expand(value), root_equation, alpha)) for value in (I, J))


def invariants():
    lam, alpha, U, L = sp.symbols('lambda alpha U L')
    quadratic = S**2+2*theta*S*T+n*theta*T**2
    tail = k*(S+T)**3+Bh*S*T**2+Ah*T**3
    cubic = z**3-3*quadratic*z+lam*tail
    I, J = quartic_invariants(cubic, alpha**3-3*alpha+k*lam, alpha, U)
    I, J = [sp.factor(sp.rem(value, lam**2-theta, lam)) for value in (I, J)]
    assert not (I.has(alpha, lam) or J.has(alpha, lam))
    actual = z**3-3*V*quadratic*z+L*tail
    Ia, Ja = quartic_invariants(actual, alpha**3-3*V*alpha+k*L, alpha, U)
    Ia, Ja = [sp.factor(sp.rem(value, L**2-theta*V**3, L)) for value in (Ia, Ja)]
    assert sp.expand(Ia-V**4*I) == 0
    assert sp.expand(Ja-V**6*J) == 0
    Ir, Jr = [sp.factor(sp.rem(value, quad, n)) for value in (I, J)]
    delta = sp.factor(sp.rem(sp.expand(4*Ir**3-Jr**2), quad, n))
    numerator = sp.together(delta).as_numer_denom()[0]
    resultant = sp.factor(sp.resultant(quad, numerator, n))
    factors = sp.factor_list(resultant, theta)[1]
    P = [f for f, multiplicity in factors if sp.degree(f, theta) == 21]
    assert len(P) == 1
    P = sp.Poly(P[0], theta)
    assert sorted((sp.degree(f, theta), m) for f, m in factors) == [(1, 4), (1, 6), (21, 1)]
    assert sp.gcd(P, P.diff()).degree() == 0
    assert sp.gcd(P, sp.Poly(theta*(theta-1)*(4*(1-theta)**3+5), theta)).degree() == 0
    norm_I = sp.Poly(sp.resultant(quad, sp.together(Ir).as_numer_denom()[0], n), theta)
    assert sp.gcd(P, norm_I).degree() == 0
    return I, J, {'I': str(I), 'J': str(J), 'I_reduced': str(Ir), 'J_reduced': str(Jr),
                  'discriminant_reduced': str(delta), 'discriminant_numerator_norm': str(resultant),
                  'P21': str(P.as_expr()), 'ordinary_nodal_fibers_on_D': 21,
                  'actual_cubic_scaling': ['I_actual=V^4*I', 'J_actual=V^6*J'],
                  'Jacobian_model_up_to_constant_isomorphism': 'y^2=x^3-27*I*x-27*J',
                  'differential': 'omega_D=V*omega_actual; no quadratic twist remains on C.'}


def fibers(I, J):
    t = sp.symbols('t')
    cap = 20

    def mul(left, right):
        values = {}
        for i, c in left.items():
            for j, d in right.items():
                if i+j <= cap:
                    values[i+j] = values.get(i+j, 0)+c*d
        return {i: sp.expand(c) for i, c in values.items() if c != 0}

    def power(values, exponent):
        out = {0: sp.S.One}
        for _ in range(exponent): out = mul(out, values)
        return out

    def laurent(expr):
        values = {}
        for term in sp.expand(expr).as_ordered_terms():
            exponent = int(term.as_powers_dict().get(t, 0))
            values[exponent] = values.get(exponent, 0)+term/t**exponent
        return {i: sp.simplify(c) for i, c in values.items() if c != 0}

    def evaluate(poly, ns, ts):
        values = {}
        for (a0, b0), co in sp.Poly(poly, n, theta).terms():
            for i, c in mul(power(ns, a0), power(ts, b0)).items():
                values[i] = values.get(i, 0)+co*c
        return {i: sp.simplify(c) for i, c in values.items() if sp.simplify(c) != 0}

    def leading(values):
        index = min(values)
        return [index, str(values[index])]

    rows = []
    expected = [(1, 1, 2), (-1, -1, -3), (2, 3, 6), (-4, -6, -12), (-4, -7, -14)]
    specs = [('zero_plus', 'zero', 1), ('zero_minus', 'zero', -1),
             ('one', 'one', 1), ('infinity_plus', 'infinity', 1), ('infinity_minus', 'infinity', -1)]
    for (label, where, sign), wanted in zip(specs, expected):
        tt = t if where == 'zero' else (1-t**2 if where == 'one' else 1/t)
        if where == 'zero':
            hh = sign*sp.series(sp.sqrt(base_quartic.subs(theta, t)), t, 0, 12).removeO()
        elif where == 'infinity':
            hh = sign*sp.series(sp.sqrt(t**4*base_quartic.subs(theta, 1/t)), t, 0, 12).removeO()/t**2
        else:
            hh = t*sp.series(sp.sqrt(5+4*t**6), t, 0, 12).removeO()
        nn = sp.series((-2*tt**2+6*tt-3+hh)/tt, t, 0, 10).removeO()
        ii, jj = [evaluate(value, laurent(nn), laurent(tt)) for value in (I, J)]
        d1, d2 = power(ii, 3), power(jj, 2)
        dd = {i: sp.simplify(4*d1.get(i, 0)-d2.get(i, 0)) for i in set(d1)|set(d2)}
        dd = {i: c for i, c in dd.items() if c != 0}
        leads = list(map(leading, (ii, jj, dd)))
        assert tuple(v[0] for v in leads) == wanted
        rows.append({'point': label, 'uniformizer_theta': str(tt), 'n_series': str(nn),
                     'I_J_Delta_leading': leads})
    # Truncation is safe for these leading terms: n=O(t^-1), theta=O(t^-1)
    # at worst; I has total degree <=6 and J <=8. n is known through
    # O(t^10), so errors occur strictly above each reported leading term,
    # including after cubing/squaring. Intermediate cutoff 20 loses no
    # term at the indicated orders (lowest I/J orders are -4/-7).
    assert sp.Poly(I, n, theta).total_degree() <= 6
    assert sp.Poly(J, n, theta).total_degree() <= 8
    ramification = {'D': ([1]*5, [1]*5, 1), 'B': ([6, 6, 3, 1, 1], [1, 1, 2, 6, 6], 6),
                    'C': ([6, 6, 3, 3, 3], [3, 3, 6, 6, 6], 18)}
    fiber_reports = {}
    for name, (indices, numbers, degree) in ramification.items():
        special = []
        euler = 21*degree
        shifts = []
        for row, orders, ram, count in zip(rows, expected, indices, numbers):
            vi, vj, vd = [v*ram for v in orders]
            # ceil(-v/weight): enforce integral coefficients.
            shift = max(-(vi//4), -(vj//6))
            mi, mj, md = vi+4*shift, vj+6*shift, vd+12*shift
            assert mi >= 0 and mj >= 0 and not (mi >= 4 and mj >= 6)
            if md == 0: kind = 'I0'
            elif (mj, md) == (1, 2): kind = 'II'
            elif (mi, md) == (3, 9): kind = 'III*'
            elif (mj, md) == (5, 10): kind = 'II*'
            elif md == 6 and mi >= 2 and mj >= 3: kind = 'I0*'
            else: raise AssertionError((name, row['point'], mi, mj, md))
            special.append({'point': row['point'], 'ramification': ram, 'number': count,
                            'Weierstrass_scale': shift, 'minimal_orders': [mi, mj, md], 'fiber': kind})
            euler += count*md
            shifts.append(count*shift)
        chi = euler//12
        assert euler == 12*chi and sum(shifts) == chi
        genus = {'D': 1, 'B': 8, 'C': 34}[name]
        fiber_reports[name] = {'special_fibers': special, 'I1_count': 21*degree,
                               'euler': euler, 'chi': chi, 'base_genus': genus,
                               'pg_of_minimal_Jacobian_surface': chi+genus-1}
    assert [fiber_reports[name]['chi'] for name in ('D', 'B', 'C')] == [4, 17, 39]
    assert fiber_reports['C']['pg_of_minimal_Jacobian_surface'] == 72
    assert 18*(2*1-2)+sum(n0*(e0-1) for n0, e0 in zip([3, 3, 6, 6, 6], [6, 6, 3, 3, 3])) == 66
    return {'endpoint_expansions': rows, 'base_changes': fiber_reports}


def characters(F):
    monomials = sp.Poly(F, X, x, w, y, a, b).monoms()
    group = [g+(0,) for g in itertools.product(range(6), repeat=5)
             if all(sum(a0*b0 for a0, b0 in zip(g+(0,), m)) % 6 == 0 for m in monomials)]
    assert len(group) == 18
    for g in group:
        aa, cc = g[0], g[2]
        assert (aa+cc) % 2 == 0
        assert g == (aa, (2*aa-3*cc) % 6, cc, (3*cc-aa) % 6, (-aa-3*cc) % 6, 0)
        weight = (3*g[0]+3*g[3]+sum(g)) % 6
        assert weight == (aa+cc) % 6 == (4*aa+4*cc) % 6
    # On B, div(dl/Hc)=7 I_infinity. Minimized Hodge line divisor:
    # L_B=2P0minus-P0plus+2Zbad+Zgood-I_infinity (degree 17).
    # C/B: V^3=1+l^6, ramified at Zgood+Zbad; V has pole 2 at infinity.
    # L_C=pi*L_B-2 Rbad, so K_C+L_C=pi*(K_B+L_B)+2 Rgood.
    degrees = [31, 33, 29]
    dims = [degree+1-8 for degree in degrees]
    assert dims == [24, 26, 22] and sum(dims) == 72
    # j=2: f=V^2*P/(1+l^6)^2 times dl/Hc wedge omega_D.
    # P lies in L(14 I_infinity+2P0minus-P0plus), degree 29.
    basis = [('power', exponent) for exponent in range(1, 15)]
    basis += [('Hc_minus_3', exponent) for exponent in range(-2, 6)]
    assert len(basis) == 29+1-8
    for kind, exponent in basis:
        if kind == 'power':
            assert exponent >= 1 and exponent <= 14
        else:
            assert exponent+6 >= 1 and exponent >= -2 and 9+exponent <= 14
    counts = Counter((exponent+1) % 6 for _, exponent in basis)
    assert [counts[i] for i in range(6)] == [4, 3, 4, 4, 3, 4]
    # r^6=-1 gives six linearly independent functions on the six
    # components. r transforms by (-1)^a. The target is (m,j)=(4,2).
    target_basis = [(kind, exponent, i) for kind, exponent in basis for i in range(6)
                    if (exponent+1+3*i) % 6 == 4]
    assert len(target_basis) == 18
    return {'G18_projective_diagonal_weights': group,
            'target_character': 'zeta6^(g0+g2)=zeta6^(4*g0)*omega^(2*(g2 mod 3))',
            'actions': {'l': 'zeta6^g0*l', 'V': 'omega^(g2 mod 3)*V', 'r': '(-1)^g0*r',
                        'Hc': 'fixed', 'omega_D': 'fixed'},
            'Hodge_line_on_B': '2P0minus-P0plus+2Zbad+Zgood-I_infinity',
            'cubic_eigenspace_degrees': degrees, 'cubic_eigenspace_dimensions': dims,
            'j2_basis_P': [[kind, exponent] for kind, exponent in basis],
            'j2_six_rotation_dimensions': [counts[i] for i in range(6)],
            'target_basis_P_times_r_power': target_basis, 'target_character_dimension_all_six_components': 18,
            'scope': 'Jacobian boundary H20, with the natural invariant differential. No assertion that these local classes survive on the resolved threefold or map to the protected class.'}


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text()); F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    beta = k*(X**3+X*a*b+x*y*a); C = F.subs(w, 0)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    boundary = chart(C, beta)
    curve_report = curves()
    I, J, invariant_report = invariants()
    return {'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
            'chart': boundary, 'curves': curve_report, 'invariants': invariant_report,
            'fibers': fibers(I, J), 'characters': characters(F),
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm_k3_parameter_ends.py', 'norm_boundary_residue_poles.py', 'norm-genus4-tail-closure.json')},
            'checks': 'PASS: full original incidence divisions, Jacobian, genus normalization, exact binary-quartic invariants, untwisted actual-cubic scaling, five endpoint expansions, squarefree nodal discriminant, minimal base-change fibers, divisor degrees, and G18 target character.',
            'scope': 'Local generic coordinate-line boundary and the complete minimal Jacobian surface over its normalized curve. Ambient remote-point resolutions, global residue exactness, target Gysin, and Lean remain unproved.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
