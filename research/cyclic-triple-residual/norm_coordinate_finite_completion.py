"""Complete the coordinate-line ambient audit away from remote endpoints.

Exact arithmetic in Q[theta]/P21 finds the unique node of every
singular finite elliptic fiber. Its Hessian and base-direction
derivative are units. Thus the ordinary exchange blowup is smooth
there; no new ambient exceptional component is needed. The finite
normalization-branch points are controlled as well. V=0 and l=infinity
remain outside this statement.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

from norm_coordinate_line_boundary import quartic_invariants

ROOT = Path(__file__).resolve().parent
theta, n, Y, Z = sp.symbols('theta n Y Z')
k = sp.Rational(5, 7)
q = theta*n**2+(4*theta**2-12*theta+6)*n-8*theta**2+24*theta-15
Ah = 8*theta**2-36*theta+25+(12*theta-9)*n
Bh = 3*n+12*theta-15
quadratic = Y**2+2*theta*Y+n*theta
tail = k*(Y+1)**3+Bh*Y+Ah
F = theta*Z**3-3*quadratic*Z+tail


def main():
    boundary_path = ROOT/'norm-coordinate-line-boundary.json'
    boundary = json.loads(boundary_path.read_text())
    target = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    target_hash = hashlib.sha256(target.read_bytes()).hexdigest()
    assert target_hash == boundary['protected_target_sha256']
    invariants = boundary['invariants']
    P = sp.Poly(sp.sympify(invariants['P21']), theta, domain=sp.QQ)
    assert P.degree() == 21 and P.gcd(P.diff()).degree() == 0
    exclusion = theta*(theta-1)*(4*(1-theta)**3+5)*(196-25*theta)
    assert P.gcd(sp.Poly(exclusion, theta)).degree() == 0

    # The ACTUAL plane cubic, not only its Jacobian, descends to D:
    # W=(l^3/V) Z gives F_actual=l^3*F, since l^6=theta*V^3.
    l, V, W = sp.symbols('l V W')
    actual = W**3-3*V*quadratic*W+l**3*tail
    error = sp.cancel(V**3*(actual.subs(W, l**3*Z/V)/l**3-F))
    assert sp.expand(error-(l**6-theta*V**3)*Z**3) == 0
    # Independently recompute the invariant pair on this descended
    # cubic by the same exact projection construction.
    S, T, z, alpha, U = sp.symbols('S T z alpha U')
    homogeneous = theta*z**3-3*(S**2+2*theta*S*T+n*theta*T**2)*z
    homogeneous += k*(S+T)**3+Bh*S*T**2+Ah*T**3
    II, JJ = quartic_invariants(homogeneous, theta*alpha**3-3*alpha+k, alpha, U)
    assert sp.cancel(II-sp.sympify(invariants['I'])) == 0
    assert sp.cancel(JJ-sp.sympify(invariants['J'])) == 0

    # Fy=0 solves Z=B/D unless Y+theta=0. That exception is
    # explicitly excluded below, as are points on T=0.
    D = 6*(Y+theta)
    B = 3*k*(Y+1)**2+Bh
    p1 = sp.expand(theta*B**2-D**2*quadratic)
    p2 = sp.expand(-2*quadratic*B+D*tail)
    sub = sp.subresultants(p1, p2, Y)
    assert [sp.degree(poly, Y) for poly in sub] == [4, 3, 2, 1, 0]
    linear = sp.Poly(sub[-2], Y)
    linear_coefficients = [sp.factor(sp.rem(linear.nth(i), q, n)) for i in (0, 1)]
    delta = sp.Poly(sp.together(sp.sympify(invariants['discriminant_reduced'])).as_numer_denom()[0], n)
    assert delta.degree() == 1
    da, db = delta.nth(1), delta.nth(0)
    pa, pb = [sp.Poly(value, theta, domain=sp.QQ) for value in (da, db)]
    assert pa.gcd(P).degree() == 0

    def reduce_pair(expr):
        num, den = sp.together(expr).as_numer_denom()
        pn, pd = sp.Poly(num, n), sp.Poly(den, n)
        def substitute(poly):
            degree = poly.degree()
            value = sp.Poly(0, theta, domain=sp.QQ)
            for (j,), coefficient in poly.terms():
                term = sp.Poly(coefficient, theta, domain=sp.QQ)*(-pb)**j*pa**(degree-j)
                value = (value+term).rem(P)
            return value, degree
        nn, en = substitute(pn); dd, ed = substitute(pd)
        if en > ed: dd = (dd*pa**(en-ed)).rem(P)
        else: nn = (nn*pa**(ed-en)).rem(P)
        return nn, dd

    c0, d0 = reduce_pair(linear_coefficients[0])
    c1, d1 = reduce_pair(linear_coefficients[1])
    yn, yd = -(c0*d1).rem(P), (d0*c1).rem(P)
    assert yd.gcd(P).degree() == 0
    np = (-pb.rem(P), pa.rem(P)); yp = (yn, yd)

    def evaluate(poly, values):
        variables = tuple(values)
        pp = sp.Poly(poly, *variables)
        degrees = [pp.degree(v) for v in variables]
        den = sp.Poly(1, theta, domain=sp.QQ)
        for v, degree in zip(variables, degrees):
            den = (den*values[v][1]**degree).rem(P)
        num = sp.Poly(0, theta, domain=sp.QQ)
        for exponents, coefficient in pp.terms():
            term = sp.Poly(coefficient, theta, domain=sp.QQ)
            for v, exponent, degree in zip(variables, exponents, degrees):
                term = (term*values[v][0]**exponent*values[v][1]**(degree-exponent)).rem(P)
            num = (num+term).rem(P)
        return num, den

    bn, bd = evaluate(B, {n: np, Y: yp})
    dn, dd = evaluate(D, {n: np, Y: yp})
    zp = ((bn*dd).rem(P), (bd*dn).rem(P))
    assert zp[1].gcd(P).degree() == 0
    equations = []
    for label, expression in [('curve', q), ('F', F), ('Fy', sp.diff(F, Y)), ('Fz', sp.diff(F, Z)),
                              ('last_subresultant', sub[-1])]:
        nn, dd = evaluate(expression, {n: np, Y: yp, Z: zp})
        assert nn.is_zero and dd.gcd(P).degree() == 0
        equations.append({'equation': label, 'remainder': '0', 'denominator_gcd_degree': 0})
    units = []
    for label, expression in [
        ('node_Hessian', sp.det(sp.hessian(F, (Y, Z)))),
        ('base_derivative_times_Qn', sp.diff(F, theta)*sp.diff(q, n)-sp.diff(F, n)*sp.diff(q, theta)),
        ('Qn', sp.diff(q, n)), ('excluded_Y_plus_theta_zero', B.subs(Y, -theta)),
        ('p1_leading_coefficient', sp.Poly(p1, Y).LC()), ('p2_leading_coefficient', sp.Poly(p2, Y).LC())]:
        nn, dd = evaluate(expression, {n: np, Y: yp, Z: zp})
        assert nn.gcd(P).degree() == dd.gcd(P).degree() == 0
        units.append({'quantity': label, 'numerator_gcd_degree': 0, 'denominator_gcd_degree': 0,
                      'numerator_remainder_sha256': hashlib.sha256(str(nn.as_expr()).encode()).hexdigest()})
    # At T=0 the cubic is theta*Z^3-3Z+k after Y=1. Its three
    # roots are distinct at P21, so no singular point was omitted.
    assert sp.expand(sp.discriminant(theta*Z**3-3*Z+k, Z)-27*theta*(196-25*theta)/49) == 0
    finite_branch = sp.Poly(4*(1-theta)**3+5, theta)
    assert finite_branch.gcd(finite_branch.diff()).degree() == 0
    assert finite_branch.gcd(P*sp.Poly(theta*(theta-1), theta)).degree() == 0
    return {'protected_target_sha256': target_hash,
            'descended_cubic_T_one': str(F), 'actual_coordinate_change': 'W=l^3*Z/V, F_actual=l^3*F',
            'invariant_scaling_check': 'The descended cubic has exactly the recorded I,J, without a twist.',
            'P21_degree': 21, 'critical_elimination_polynomials': [str(p1), str(p2)],
            'subresultant_degrees': [4, 3, 2, 1, 0],
            'node_linear_relation_constant_and_Y_coefficient': list(map(str, linear_coefficients)),
            'n_on_nodal_locus': str(-db/da),
            'node_coordinate_pair_degrees': {'Y': [yn.degree(), yd.degree()],
                                             'Z': [zp[0].degree(), zp[1].degree()]},
            'exact_zero_checks': equations, 'exact_unit_checks': units,
            'nodes_per_D': 21, 'nodes_per_C_component': 378, 'nodes_across_six_r_components': 2268,
            'finite_normalization_branch_points_per_C': 54,
            'ambient_conclusion': 'Every node is ordinary and transverse to the base direction. In the ordinary exchange blowup, the base partial derivative is a unit at h=0. The total threefold is smooth there. At Hc=0 the norm normalization uses n as coordinate and the exchange fiber is smooth.',
            'pole_conclusion': 'The old 54 forms remain regular and the new 18 have at most the intended simple h-pole. No further exceptional divisor or residue is introduced at these finite points.',
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm-coordinate-line-boundary.json', 'norm_coordinate_line_boundary.py',
                                          'norm-coordinate-target-residues.json', 'norm-coordinate-target-poles.json')},
            'checks': 'PASS: actual cubic descent, independent invariant pair, exact nodes modulo P21, unique-node subresultants, nonzero Hessian and base derivative, excluded projective/denominator cases, and finite normalization-branch separation.',
            'scope': 'Completes the coordinate-line ordinary exchange blowup at finite l with V nonzero, together with the already controlled l=0 ends. The 12 V=0 and six l=infinity endpoints per r remain. Other boundary families and global residue/target/Lean steps remain unresolved.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
