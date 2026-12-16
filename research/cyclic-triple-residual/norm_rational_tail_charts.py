"""Exact continuation charts for the rational tail at the finite norm pole.

Five charts close one end and follow the other through toric bridges,
a finite-pole crossing, and a return to three old genus-four points.
These are local geometric/CAS checks, not a
Lean certificate or a complete global pole audit. Existing inputs are read
unchanged; an optional JSON output file is created exclusively.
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
s, h, p, S, T = sp.symbols('s h p S T')
E, G, H, Q, U, M, N, V, r, D = sp.symbols('E G H Q U M N V r D')
A, B, z, V0, W, c, d, q = sp.symbols('A B z V0 W c d q')


def root_zero(expr):
    num = sp.cancel(expr).as_numer_denom()[0]
    assert sp.rem(sp.rem(num, V**3-1, V), r**6+1, r) == 0


def toric_divide(coefficient, sa, pa):
    """Divide in C[s,h,p]/(hp-s^3); coefficients may contain units."""
    terms = []
    for (aa, bb), value in sp.Poly(coefficient, s, p).terms():
        hh = max(pa-bb, 0)
        aa -= sa+3*hh
        bb += hh-pa
        assert min(aa, bb) >= 0
        terms.append(value*s**aa*p**bb*h**hh)
    result = sp.expand(sum(terms))
    assert sp.rem(sp.expand(coefficient-s**sa*p**pa*result), h*p-s**3, h) == 0
    return result


def form_bounds(line, uc, coefficient_poles, toric):
    values = section_values(line, uc)
    variables = (A, B) if toric else (s,)
    mapping = {s: A*B, p: B**3} if toric else {}
    orders = {}
    for name, value in values.items():
        terms = sp.Poly(sp.expand(value.subs(mapping)), *variables).terms()
        orders[name] = tuple(min(ex[i] for ex, val in terms if val)
                             for i in range(len(variables)))
    minima = []
    for family in (0, 1):
        found = []
        for i in range(6):
            for j in range(3):
                ip = 6 if (i, j) == (0, 0) else i
                padding = (10 if family == 0 else 11)-ip-2*j
                factors = [(1, 'Hay' if family == 0 else 'HXy'),
                           (2 if family == 0 else 1, 'c0'),
                           (ip, 'd'), (j, 'U0'), (padding, 'p0')]
                result = tuple(sum(power*orders[name][i] for power, name in factors)
                               - coefficient_poles[i] for i in range(len(variables)))
                assert min(result) >= 0
                found.append(result)
        minima.append(tuple(min(row[i] for row in found) for i in range(len(variables))))
    return orders, minima


def exchange_check(beta, line, uc, toric):
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    equation = sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T, 1).subs(V, V0+s**6*W))
    if not toric:
        assert equation.subs({s: 0, S: 0}) == z**3
        assert sp.diff(equation, s).subs({s: 0, S: 0}) == 0
        assert sp.diff(equation, S).subs({s: 0, S: 0}) == 0
        assert sp.det(sp.hessian(equation, (s, S))).subs({s: 0, S: 0}) == -(k*r)**2
        return 'Exact critical section s=S=0, kernel z^3, transverse Hessian -(kr)^2.'
    equation = sp.expand(equation.subs({s: A*B, p: B**3}))
    tangent = z**3-3*V0*S**2*z+k*r*A*B*S
    remainder = sp.expand(equation-tangent)
    exponents = [ex for ex, val in sp.Poly(remainder, A, B, S, z).terms() if val]
    assert all(ex[0] >= 3 and ex[1] >= 3 and sum(ex) >= 6 for ex in exponents)
    for which in (0, 1):
        mapping = ({A: q, B: q*d, S: q*c, z: q*z} if which == 0
                   else {B: q, A: q*d, S: q*c, z: q*z})
        chart = sp.expand(equation.subs(mapping, simultaneous=True)/q**3)
        principal = z**3-3*V0*c**2*z+k*r*d*c
        correction = sp.expand(chart-principal)
        assert all(ex[0] >= 3 and ex[1] >= 3
                   for ex, val in sp.Poly(correction, q, d).terms() if val)
        assert chart.subs({c: 0, d: 0}) == z**3
        assert sp.diff(chart, c).subs({c: 0, d: 0}) == 0
        assert sp.diff(chart, d).subs({c: 0, d: 0}) == 0
        assert sp.det(sp.hessian(chart, (c, d))).subs({c: 0, d: 0}) == -(k*r)**2
    return {'remainder_orders_A_B': [min(ex[i] for ex in exponents) for i in (0, 1)],
            'remainder_total_order': min(map(sum, exponents)),
            'blowup': 'Both singular cubic charts have exact critical section d=c=0 and kernel z^3; the correction is divisible by q^3*d^3.'}


def construct(C, beta, line, uc, orders, dependent, toric, row4=False,
              extra_D=None, row_factor=None):
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    root = V**3-1-s**6-line[0][0]**6
    incidence = sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6-root*S**6), S, T)
    coefficients = [incidence.coeff_monomial(S**(6-j)*T**j) for j in range(7)]
    if row4:
        # This determinant-one row operation is necessary before division.
        if row_factor is None:
            row_factor = s**2*(D if extra_D else p)
        coefficients[4] = sp.expand(coefficients[4]-row_factor*coefficients[3])
    divided = []
    for j, (sa, pa) in enumerate(orders):
        if toric:
            value = toric_divide(coefficients[j], sa, pa)
        else:
            value = sp.cancel(coefficients[j]/s**sa)
            assert not value.as_numer_denom()[1].has(s, p)
        if extra_D:
            value = sp.expand(value/D**extra_D[j])
        divided.append(value)
    exceptional = [sp.factor(value.subs({s: 0, h: 0})) for value in divided]
    ambient = [aa for j in (0, 1, 3) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((s, p)+tuple(dependent)).det())
    product = s**sum(row[0] for row in orders)*p**sum(row[1] for row in orders)
    if extra_D:
        product *= D**sum(extra_D)
    coefficient = sp.factor(volume/product*(p if toric else 1))
    poles_s = -coefficient.as_powers_dict().get(s, 0)
    poles_p = -coefficient.as_powers_dict().get(p, 0)
    poles = tuple(map(int, (poles_s, poles_s+3*poles_p) if toric else (poles_s,)))
    section_orders, bounds = form_bounds(line, uc, poles, toric)
    data = {'line': [[str(aa), str(bb)] for aa, bb in line],
            'norm_coefficients': list(map(str, uc)), 'root_equation': str(root),
            'incidence_divisors_s_p': orders, 'extra_unit_D_powers': extra_D,
            'row_operation': f'coefficient4 -= ({row_factor})*coefficient3' if row4 else None,
            'initial_equations_s_h_zero': list(map(str, exceptional)),
            'ambient_volume': str(volume), 'canonical_coefficient': str(coefficient),
            'section_orders': section_orders, 'final_form_lower_bounds': bounds,
            'exchange': exchange_check(beta, line, uc, toric)}
    return data, exceptional


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C = sp.expand(F.subs(w, 0)); beta = k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    dependent = (E, G, H, Q, U, M, N)
    root_note = 'V^3=1 on each exceptional component, r^6=-1; both roots are units.'

    # I. The old E=infinity end is the ordinary point p=0 in this chart.
    line = [(s**5*E, s**10*G), (s**31*H, r+s**39*Q),
            (0, 1), (s, s**9*p), (1, 0)]
    uc = (V+s**39*U, s**8*M, s**13*N)
    infinity, eq = construct(C, beta, line, uc, [(i, 0) for i in (39, 8, 13, 21, 26, 31, 39)], dependent, False)
    sol = {E: k*r/(9*V**3), M: k**2*r**2/(27*V**5),
           N: k**3*r**4/(81*V**8)-k*r**2*p/V**2}
    sol[G] = 3*V**2*sol[N]/(k*r)
    sol[H] = -k*sol[G]**3/(6*r**4)
    sol[Q] = (sol[N]**3-k*r*p*sol[G]**3)/(6*r**5)
    sol[U] = k*sol[E]*sol[H]/(3*V**2)
    for value in eq: root_zero(value.subs(sol, simultaneous=True))
    jac = sp.factor(sp.Matrix(eq).jacobian(dependent).det().subs(sol, simultaneous=True))
    assert jac.subs(p, 0) != 0
    assert sp.cancel(jac/(p-k**2*r**2/(81*V**6))**3).is_rational_function(V, r)
    assert not sp.cancel(jac/(p-k**2*r**2/(81*V**6))**3).has(p)
    assert infinity['final_form_lower_bounds'] == [(17,), (9,)]
    infinity.update({'component': {str(key):str(value) for key,value in sol.items()},
                     'normal_jacobian': str(jac), 'normal_jacobian_at_p_zero': str(sp.factor(jac.subs(p, 0))),
                     'scope': 'Closes old E=infinity at p=0. Covers finite p except p=k^2*r^2/(81*V^6), whose crossing was treated in the preceding checkpoint.'})

    # II. At old E=0, use p=s^3*tau_old and h=1/tau_old: hp=s^3.
    line = [(s**5*E, s**7*p*G), (s**22*p**3*H, r+s**27*p**4*Q),
            (0, 1), (s, s**6*p), (1, 0)]
    uc = (V+s**30*p**3*U, s**8*M, s**10*p*N)
    zero, eq = construct(C, beta, line, uc,
                         [(30,3),(8,0),(10,1),(15,2),(20,2),(22,3),(27,4)], dependent, True)
    sol = {E:k*r/(9*V**3), G:-3*r, H:9*k/(2*r), Q:9*k/(2*r),
           U:k**3/(6*V**5), M:k**2*r**2/(27*V**5), N:-k*r**2/V**2}
    for value in eq: root_zero(value.subs(sol, simultaneous=True))
    jac = sp.factor(sp.Matrix(eq).jacobian(dependent).det().subs(sol, simultaneous=True))
    assert not jac.has(p) and jac != 0
    assert zero['canonical_coefficient'] == '1/(p**2*s**17)'
    assert zero['final_form_lower_bounds'] == [(11,17),(6,9)]
    zero.update({'component': {str(key):str(value) for key,value in sol.items()},
                 'normal_jacobian': str(jac),
                 'scope': 'Controls the old E=0 toric crossing and every finite p on the new rational component; p=infinity is addressed by the next chart.'})

    # III. The preceding p=infinity: new p=s^3*p_old, h=1/p_old.
    line = [(s**5*E, s**4*p*G), (s**13*p**3*H, r+s**15*p**4*Q),
            (0, 1), (s, s**3*p), (1, 0)]
    uc = (V+s**21*p**3*U, s**8*M, s**7*p*N)
    middle, eq = construct(C, beta, line, uc,
                           [(21,3),(8,0),(7,1),(9,2),(14,2),(13,3),(15,4)], dependent, True, True)
    sol = {E:(5*p**2+3*k**2*r**4/V**3)/(k*r*(4*p+27*r**2)), G:-3*r, N:-k*r**2/V**2}
    sol[M] = (6*p+k*r*sol[E])/(3*V**2)
    sol[H] = -k*sol[G]*(p+sol[G]**2)/(6*r**4)
    sol[Q] = -k*sol[G]**3/(6*r**4)
    sol[U] = k*sol[E]*sol[H]/(3*V**2)
    for value in eq: root_zero(value.subs(sol, simultaneous=True))
    jac = sp.factor(sp.Matrix(eq).jacobian(dependent).det().subs(sol, simultaneous=True))
    unit = sp.cancel(jac/(4*p+27*r**2))
    assert not unit.has(p) and unit != 0
    pole_numerator = sp.rem((5*p**2*V**3+3*k**2*r**4).subs(p,-27*r**2/4),V**3-1,V)
    assert sp.cancel(pole_numerator/r**4).is_nonzero
    assert middle['canonical_coefficient'] == '1/(p**2*s**11)'
    assert middle['final_form_lower_bounds'] == [(5,11),(3,6)]
    middle.update({'component': {str(key):str(value) for key,value in sol.items()},
                   'normal_jacobian': str(jac), 'finite_pole': '-27*r^2/4',
                   'scope': 'Controls the previous p=infinity crossing and the finite new p component except -27*r^2/4. The new p=infinity end is not audited.'})

    # IV. At p_old=-27*r^2/4, E_old has a pole. Set h=1/E_old,
    # p=s^3*E_old, again hp=s^3. D is the previous p, a unit here.
    dependent4 = (D, G, H, Q, U, M, N)
    line = [(s**2*p, s**4*D*G), (s**13*D**3*H, r+s**15*D**4*Q),
            (0, 1), (s, s**3*D), (1, 0)]
    uc = (V+s**18*p*D**3*U, s**5*p*M, s**7*D*N)
    pole, eq = construct(C, beta, line, uc,
                         [(18,1),(5,1),(7,0),(9,0),(11,1),(13,0),(15,0)],
                         dependent4, True, True, [3,0,1,2,2,3,4])
    center = {D:-27*r**2/4, G:-3*r, H:9*k/(8*r), Q:9*k/(2*r),
              U:3*k**2/(8*r*V**2), M:k*r/(3*V**2), N:-k*r**2/V**2}
    for value in eq: root_zero(value.subs(p, 0).subs(center, simultaneous=True))
    jac = sp.factor(sp.Matrix(eq).jacobian(dependent4).det().subs(p, 0).subs(center, simultaneous=True))
    assert jac != 0 and len(sp.Poly(jac,V,r).terms()) == 1
    assert pole['canonical_coefficient'] == '-1/(D**3*s**11)'
    assert pole['final_form_lower_bounds'] == [(5,5),(3,3)]

    # Eliminate the remaining coefficient variables on h=s=0.
    f3 = D*(G**2+3*r*G+3*r*p+2*p*G)+r*p**2*(p+3*G)
    f4 = 2*D*(r+G)+r*p**2-3*r*G**2
    assert sp.cancel(eq[3]+k*f3/D) == 0
    assert sp.cancel(eq[4]-k*f4) == 0
    quartic = sp.expand((3*G**2-p**2)*(G**2+3*r*G+3*r*p+2*p*G)
                        +2*(r+G)*p**2*(p+3*G))
    assert quartic == 3*G**4+6*G**3*p+9*G**3*r+5*G**2*p**2+9*G**2*p*r+3*G*p**2*r-p**3*r
    t = sp.symbols('t')
    P = 9*t**3+9*t**2+3*t-1
    R = 3*t**2+6*t+5
    parametrization = {p:-r*P/(t**2*R), G:-r*P/(t*R),
                       D:-r**2*P**2/(2*t**3*(2*t+1)*R)}
    assert sp.cancel(f3.subs(parametrization, simultaneous=True)) == 0
    assert sp.cancel(f4.subs(parametrization, simultaneous=True)) == 0
    assert sp.cancel(quartic.subs(parametrization, simultaneous=True)) == 0
    assert sp.limit(parametrization[p], t, sp.oo) == 0
    assert sp.limit(parametrization[G], t, sp.oo) == -3*r
    assert sp.limit(parametrization[D], t, sp.oo) == -27*r**2/4
    # The inverse parameter G/p proves rationality on the nonempty open.
    assert sp.cancel(parametrization[G]/parametrization[p]) == t
    assert sp.gcd(P,sp.diff(P,t)) == 1
    assert sp.gcd(P,t*(2*t+1)*R) == 1
    curve_jac = sp.factor(sp.Matrix([f3.subs(G,t*p),f4.subs(G,t*p)])
                          .jacobian((D,p)).det()
                          .subs(parametrization,simultaneous=True))
    assert curve_jac == r**4*P**3/(t**4*R**2)
    generic = {M:k*(p+r)/(3*V**2),
               N:k*(D*p**2+3*D*p*r+p**3*r+2*D*p*G+D*G*r)/(3*D*V**2),
               H:-k*G*(D+3*p*G+G**2)/(6*r**4), Q:-k*G**3/(6*r**4)}
    generic[U] = k*generic[H]/(3*V**2)
    for index in (0,1,2,5,6):
        assert sp.cancel(eq[index].subs(generic,simultaneous=True)) == 0
    linear_jac = sp.factor(sp.Matrix([eq[index] for index in (0,1,2,5,6)])
                           .jacobian((U,M,N,H,Q)).det())
    assert linear_jac == 972*V**6*r**10
    # Projective quartic: its ordinary triple point has three distinct
    # tangents, while the branch at t=infinity is the displayed crossing.
    assert sp.discriminant(9*t**3+9*t**2+3*t-1,t) != 0
    pole.update({'center': {str(key):str(value) for key,value in center.items()},
                 'center_normal_jacobian': str(jac),
                 'exceptional_curve_equations': [str(f3),str(f4)],
                 'exceptional_plane_quartic': str(quartic),
                 'rational_parameter': {str(key):str(value) for key,value in parametrization.items()},
                 'remaining_coefficient_values': {str(key):str(value) for key,value in generic.items()},
                 'curve_jacobian_D_p_with_t_fixed': str(curve_jac),
                 'other_five_equations_jacobian': str(linear_jac),
                 'crossing_parameter': 't=infinity',
                 'points_needing_further_charts': 't=0, -1/2, the two roots of 3t^2+6t+5, and the three roots of 9t^3+9t^2+3t-1; the last three are handled next.',
                 'scope': 'Controls the finite-pole toric crossing at t=infinity and every finite t outside the seven listed points. The normal surface is smooth there using t as coordinate, including branch points of its projection to p; the exchange is A2 and the forms have remaining s orders at least 5 and 3.'})

    # V. At a root of P(t), previous D=p^2*D_new and G=p*G_new.
    # The resulting hp=s^3 chart returns exactly to the earlier genus-four
    # model and resolves its three lambda=infinity, eta=0 missing points.
    line = [(s**2*p, s**4*p**3*D*G),
            (s**13*p**9*D**3*H, r+s**15*p**11*D**4*Q),
            (0,1), (s,s**3*p**2*D), (1,0)]
    uc = (V+s**18*p**10*D**3*U, s**5*p*M, s**7*p**3*D*N)
    returning, eq = construct(C,beta,line,uc,
                               [(18,10),(5,1),(7,3),(9,5),(11,7),(13,9),(15,11)],
                               dependent4,True,True,[3,0,1,2,2,3,4],s**2*p**2*D)
    center = {D:(3*G**2-1)/2, M:k*r/(3*V**2),
              N:k*r*(G+3+2/(3*G**2-1))/(3*V**2)}
    center[H] = -k*G*(center[D]+3*G+G**2)/(6*r**4)
    center[Q] = -k*G**3/(6*r**4)
    center[U] = k*center[H]/(3*V**2)
    PG = P.subs(t,G)
    for value in eq:
        num = sp.cancel(value.subs(p,0).subs(center,simultaneous=True)).as_numer_denom()[0]
        assert sp.rem(num,PG,G) == 0
    jac = sp.factor(sp.Matrix(eq).jacobian(dependent4).det().subs(p,0)
                    .subs(center,simultaneous=True))
    expected = 972*k**2*V**6*r**12*sp.diff(PG,G)/center[D]
    assert sp.rem(sp.cancel(jac-expected).as_numer_denom()[0],PG,G) == 0
    assert sp.gcd(PG,sp.diff(PG,G)*(3*G**2-1)) == 1
    assert returning['canonical_coefficient'] == '-1/(D**3*p**6*s**11)'
    assert returning['final_form_lower_bounds'] == [(5,14),(3,9)]
    tau0 = D/h**2
    Ez, Gz, Hz, Qz = h/D, h*G/D, h*H/D**2, h*Q/D**2
    Uz, Mz, Nz = h**2*U/D**3, h*M/D, h*N/D
    old_line = [(s**5*tau0*Ez,s**13*tau0**2*Gz),
                (s**40*tau0**5*Hz,r+s**48*tau0**6*Qz),
                (0,1),(s,s**9*tau0),(1,0)]
    old_uc = (V+s**48*tau0**6*Uz,s**8*tau0*Mz,s**16*tau0**2*Nz)
    for new,old in zip([aa for pair in line for aa in pair]+list(uc),
                       [aa for pair in old_line for aa in pair]+list(old_uc)):
        assert sp.cancel(sp.sympify(new).subs(p,s**3/h)-old) == 0
    delta = sp.symbols('delta')
    delta_relation = sp.factor(sp.resultant(PG,(delta-3)*(3*G**2-1)-6,G))
    assert sp.cancel(delta_relation/(delta**3+54)).is_nonzero
    assert not sp.cancel(delta_relation/(delta**3+54)).has(delta)
    returning.update({'crossing_polynomial':str(PG),
                      'centers':{str(key):str(value) for key,value in center.items()},
                      'normal_jacobian_mod_crossing_polynomial':str(sp.factor(expected)),
                      'original_zero_chart_change': {
                          'tau':str(tau0),'E':str(Ez),'G':str(Gz),'H':str(Hz),
                          'Q':str(Qz),'U':str(Uz),'M':str(Mz),'N':str(Nz)},
                      'old_curve_coordinates': 'lambda=9*D/(k^2*r^2*h^2), eta=h*M/(D*V), nu=h*N/(D*V); at the crossing delta=3+3/D.',
                      'delta_elimination':str(delta_relation),
                      'scope':'Closes all three lambda=infinity, eta=0, delta^3=-54 points of the earlier genus-four curve and the three P(t)=0 attachments of the new rational curve. Both descriptions refer to these same crossings.'})
    return {'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'root_conditions':root_note,
            'old_E_infinity':infinity, 'old_E_zero_bridge':zero,
            'next_infinity_bridge':middle, 'next_finite_pole_bridge':pole,
            'genus_four_return_bridge':returning,
            'checks':'PASS: five original-polynomial charts, exact toric divisions, unit crossing Jacobians, rational components, canonical volumes, all 36 form bounds, full exchange critical-section/blowup checks, exact return to three old genus-four points',
            'scope':'Local progress only. The next middle-component infinity, four new rational-curve omissions, five other old genus-four points, other exceptional endpoints, and possible other norm singularities remain. No global residue/duality or target Gysin conclusion, and no Lean HasCertificate proof.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:
            handle.write(encoded)
    print(encoded, end='')
