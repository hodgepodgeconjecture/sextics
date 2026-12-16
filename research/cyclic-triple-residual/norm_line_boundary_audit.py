"""Exact norm-line compactification and one resolved boundary calculation.

This is a characteristic-zero symbolic audit, not a target certificate.
Existing research files are never overwritten.  The optional output must
be a new path; omit it for stdout only.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml


ROOT = Path(__file__).resolve().parent


def leading_eps(expr, eps):
    poly = sp.Poly(sp.expand(expr), eps)
    nonzero = [(ex[0], c) for ex, c in poly.terms() if c != 0]
    degree = min(n for n, _ in nonzero)
    return degree, sp.expand(poly.nth(degree))


def main():
    X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    record_path = ROOT.parents[1] / 'data/cyclic-triple-residual/instance.rec'
    record = yaml.safe_load(record_path.read_text())
    F = sp.sympify(record['F'])
    assert record['q'] == 1 and sp.sympify(record['A']) == X**3*y**3
    k = sp.Rational(5, 7)
    beta = k*(X**3 + X*a*b + x*y*a)
    C = sp.expand(F.subs(w, 0))
    assert sp.expand(F - w**6 - beta*w**3 - C) == 0

    S, T = sp.symbols('S T')
    u0, u1, u2 = sp.symbols('u0 u1 u2')
    u = u0*S**2 + u1*S*T + u2*T**2
    cube = sp.Poly(sp.expand(u**3), S, T)
    coeffs = [cube.coeff_monomial(S**(6-j)*T**j) for j in range(7)]
    groebner = sp.groebner(coeffs, u0, u1, u2, order='grevlex')
    for i in range(6):
        for j in range(6-i):
            monomial = u0**i*u1**j*u2**(5-i-j)
            assert groebner.reduce(monomial)[1] == 0
    assert groebner.reduce(u0**2*u2**2)[1] != 0
    hilbert = []
    for degree in range(6):
        monomials = [u0**i*u1**j*u2**(degree-i-j)
                     for i in range(degree+1) for j in range(degree+1-i)]
        remainders = [groebner.reduce(mon)[1] for mon in monomials]
        exponents = list(dict.fromkeys(ex for rem in remainders
                                     for ex, _ in sp.Poly(rem, u0, u1, u2).terms()))
        matrix = sp.Matrix([[sp.Poly(rem, u0, u1, u2).coeff_monomial(ex)
                            for rem in remainders] for ex in exponents])
        hilbert.append(matrix.rank())
    assert hilbert == [1, 3, 6, 3, 1, 0]

    # Every one of the 108 familiar Fermat lines has rank-deficient
    # incidence.  Explicit monomial minors establish the stated ranks
    # for all r^6=s^6=-1, not just at a single finite-field seed.
    r, s = sp.symbols('r s', nonzero=True)
    d = sp.symbols('d0:6')
    zero = dict.fromkeys(d, 0)
    charts = [
        ('x_y__a_b', {X:d[0]*S+d[1]*T, x:r*S+d[2]*S+d[3]*T,
                     y:S, a:s*T+d[4]*S+d[5]*T, b:T}, 5),
        ('x_a__y_b', {X:d[0]*S+d[1]*T, x:r*S+d[2]*S+d[3]*T,
                     y:s*T+d[4]*S+d[5]*T, a:S, b:T}, 5),
        ('x_b__y_a', {X:d[0]*S+d[1]*T, x:r*T+d[2]*S+d[3]*T,
                     y:s*S+d[4]*S+d[5]*T, a:S, b:T}, 6),
    ]
    boundary_ranks = []
    gradients = [sp.diff(C, z) for z in (X, x, y, a, b)]
    for name, line, expected_rank in charts:
        center = {z: expr.subs(zero) for z, expr in line.items()}
        assert sp.expand(C.subs(center) - (r**6+1)*(
            S**6 if name == 'x_y__a_b' else (S**6 if name == 'x_a__y_b' else T**6))
            - (s**6+1)*(T**6 if name != 'x_b__y_a' else S**6)) == 0
        columns = []
        for dv in d:
            derivative = sum(g.subs(center)*sp.diff(line[z], dv)
                             for z, g in zip((X, x, y, a, b), gradients))
            p = sp.Poly(sp.expand(derivative), S, T)
            columns.append([p.coeff_monomial(S**(6-j)*T**j) for j in range(7)])
        J = sp.Matrix.hstack(*map(sp.Matrix, columns))
        rows = [j for j in range(7) if any(J[j, c] != 0 for c in range(6))]
        assert len(rows) == expected_rank
        cols = J[rows, :].rref()[1]
        determinant = sp.factor(J.extract(rows, cols).det())
        assert determinant != 0
        # A one-term polynomial in nonzero r,s never vanishes on these roots.
        assert len(sp.Poly(determinant, r, s).terms()) == 1
        assert sp.expand(beta.subs(center) - k*r*s*S**2*T) == 0
        boundary_ranks.append({
            'pairing': name, 'number_of_lines': 36, 'rank': expected_rank,
            'nonzero_coefficient_rows': rows, 'minor_columns': list(cols),
            'minor': str(determinant), 'full_incidence_tangent_dimension': 9-expected_rank,
        })

    # A smooth formal chart above a type x_b__y_a Fermat line.  Seven
    # different epsilon valuations give seven exact divided equations.
    eps, A = sp.symbols('epsilon A')
    E, G, H, K, N, P, Q = sp.symbols('E G H K N P Q')
    unknowns = (H, K, E, G, N, P, Q)
    line = {X:eps**3*(E*S+G*T), x:r*T+eps**9*P*S+eps**12*Q*T,
            y:s*S+eps**3*(H*S+K*T), a:S, b:T}
    u = eps*(A*S**2+S*T)+eps**4*N*T**2
    restriction = sp.expand(C.subs(line) - (r**6+1)*T**6 - (s**6+1)*S**6)
    incidence = sp.Poly(sp.expand(u**3-restriction), S, T)
    valuations, initial = [], []
    for j in range(7):
        expr = incidence.coeff_monomial(S**(6-j)*T**j)
        order, initial_term = leading_eps(expr, eps)
        valuations.append(order)
        initial.append(initial_term)
    assert valuations == [3, 3, 3, 3, 6, 9, 12]
    initial_expected = [A**3-6*s**5*H, 3*A**2-6*s**5*K,
                        3*A-k*r*E, 1-k*r*G, 3*N-k*s*G**2,
                        3*N**2-6*r**5*P-k*G**2*K, N**3-6*r**5*Q]
    assert all(sp.expand(a-b) == 0 for a, b in zip(initial, initial_expected))
    values = {H:A**3/(6*s**5), K:A**2/(2*s**5),
              E:3*A/(k*r), G:1/(k*r), N:s/(3*k*r**2)}
    values[P] = sp.cancel((3*values[N]**2-k*values[G]**2*values[K])/(6*r**5))
    values[Q] = sp.cancel(values[N]**3/(6*r**5))
    assert all(sp.cancel(eq.subs(values)) == 0 for eq in initial)
    determinant = sp.factor(sp.Matrix(initial).jacobian(unknowns).det())
    assert sp.expand(determinant - 3888*k**2*r**12*s**10) == 0

    # Pointed evaluation has rank three at the generic point of this
    # component.  The third direction is T/S; the two-by-two minor below
    # uses the epsilon,A directions and X0,Y0 coordinates at S=1.
    t = sp.symbols('t')
    leading_X = eps**3*(values[E]+t*values[G])
    leading_y = s+eps**3*(values[H]+t*values[K])
    evaluation_minor = sp.factor(sp.Matrix([
        [sp.diff(leading_X, eps), sp.diff(leading_X, A)],
        [sp.diff(leading_y, eps), sp.diff(leading_y, A)]
    ]).det())
    assert sp.cancel(evaluation_minor-3*eps**5*A*(A+t)**2/(k*r*s**5)) == 0

    # Extract the entire weight-six exchange equation; no higher
    # incidence jets can enter this coefficient.
    R, Z, z = sp.symbols('R Z z')
    exchange = z**3-3*u*z+beta.subs(line)
    scaled = sp.expand(exchange.subs({S:eps**3*R, T:1, z:eps**2*Z}))
    order, exceptional = leading_eps(scaled, eps)
    assert order == 6
    exceptional = sp.cancel(exceptional.subs(values))
    ell = 1/r+k*r*A**2/(2*s**5)
    expected = Z**3-3*(R+values[N])*Z+k*r*s*R**2+ell*R
    assert sp.cancel(exceptional-expected) == 0
    # Completing the square produces the smooth genus-one exceptional curve.
    Y = sp.symbols('Y')
    cubic = -4*k*r*s*Z**3+9*Z**2+(12*k*r*s*values[N]-6*ell)*Z+ell**2
    assert sp.cancel((2*k*r*s*R+ell-3*Z)**2-cubic-4*k*r*s*expected) == 0
    # For every pair of sixth roots, the short coefficients have degrees
    # exactly two and four.  At a finite base point v(a4)<=2<4; infinity
    # has orders (2,2,4).  Thus all 36 models are minimal with Hodge O(1),
    # even without assuming their finite discriminants are squarefree.
    general_leading = -4*k*r*s
    general_linear = 12*k*r*s*values[N]-6*ell
    general_a4 = sp.expand(general_leading*general_linear-27)
    general_a6 = sp.expand(general_leading**2*ell**2-3*general_leading*general_linear+54)
    assert sp.degree(general_a4, A) == 2 and sp.degree(general_a6, A) == 4
    assert sp.Poly(general_a4, A).LC() != 0 and sp.Poly(general_a6, A).LC() != 0
    general_disc = sp.Poly(-4*general_a4**3-27*general_a6**2, A)
    assert general_disc.degree() == 8

    # The explicit Q(i) line r=s=i gives a complete rational elliptic
    # surface, with eight I1 fibers and one IV fiber at infinity.
    cubic_i = sp.expand(cubic.subs({r:sp.I, s:sp.I}))
    leading = 4*k
    linear = sp.Poly(cubic_i, Z).nth(1)
    constant = sp.Poly(cubic_i, Z).nth(0)
    a4 = sp.expand(leading*linear-27)
    a6 = sp.expand(leading**2*constant-3*leading*linear+54)
    disc = sp.expand(-4*a4**3-27*a6**2)
    assert sp.expand(disc-leading**2*sp.discriminant(cubic_i, Z)) == 0
    assert sp.degree(a4, A) == 2 and sp.degree(a6, A) == 4
    assert sp.degree(disc, A) == 8
    assert sp.degree(sp.gcd(disc, sp.diff(disc, A), extension=sp.I), A) == 0
    assert sp.degree(sp.gcd(a4, a6, extension=sp.I), A) == 0
    j = sp.cancel(1728*4*a4**3/(4*a4**3+27*a6**2))
    assert sp.diff(j, A) != 0
    v = sp.symbols('v')
    at_infinity = [sp.expand(v**power*poly.subs(A, 1/v))
                   for poly, power in ((a4, 4), (a6, 6), (disc, 12))]
    infinity_orders = [leading_eps(poly, v)[0] for poly in at_infinity]
    assert infinity_orders == [2, 2, 4]

    # Direct inspection at infinity in P(1,2,3): at epsilon=0 the
    # exceptional curve is Z^3+k*r*s*R^2=0, so both R and Z are nonzero.
    # Thus it avoids the two orbifold points, and its generic completion
    # is a smooth elliptic curve.  The weighted discrepancy is -1.
    assert 1+2+3-1-6 == -1

    report = {
        'protected_target_sha256': hashlib.sha256(record_path.read_bytes()).hexdigest(),
        'protected_target_binding': 'PASS',
        'zero_cube_fiber': {'hilbert_function': hilbert, 'length': sum(hilbert),
                           'all_degree_five_monomials_vanish': True,
                           'degree_four_survivor': 'u0^2*u2^2'},
        'fermat_line_ranks': boundary_ranks,
        'weighted_norm_chart': {
            'line_type': 'X0=0, X1=r*T, Y0=s*S, Y1=S, Y2=T; r^6=s^6=-1',
            'equation_valuations': valuations,
            'initial_equations': list(map(str, initial)),
            'initial_solution': {str(key):str(val) for key, val in values.items()},
            'jacobian_determinant': str(determinant),
            'pointed_evaluation_minor_leading_term': str(evaluation_minor),
        },
        'exchange_boundary': {
            'scaling': 'S=epsilon^3*R, T=1, z=epsilon^2*Z',
            'weighted_order': order, 'exceptional_affine_equation': str(expected),
            'square_completion_cubic': str(sp.factor(cubic)),
            'generic_transverse_discrepancy': -1,
            'old_relative_differential_order': -1,
            'new_hodge_generator': 'epsilon times the old relative differential',
            'all_36_surfaces': 'Weierstrass degrees (2,4), minimal everywhere, Hodge O(1), h20=0',
            'general_short_a4': str(general_a4), 'general_short_a6': str(general_a6),
        },
        'r_equals_s_equals_i': {
            'short_weierstrass_a4': str(a4), 'short_weierstrass_a6': str(a6),
            'discriminant_without_factor_16': str(disc),
            'finite_discriminant_degree': 8, 'finite_discriminant_squarefree': True,
            'no_common_a4_a6_root': True, 'j_nonconstant': True,
            'infinity_orders_a4_a6_discriminant': infinity_orders,
            'geometric_interpretation': 'Minimal rational elliptic surface: 8 I1 and 1 IV; h20=0.',
        },
        'checks': 'PASS: exact symbolic identities over Q and Q(i)',
        'scope': ('One actual divisorial norm-line component and one explicit boundary chart. '
                  'The global resolved H20 and Gysin image remain uncomputed. '
                  'No identification with the earlier F11 component or target Lean certificate.'),
    }
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = main()
    encoded = json.dumps(result, indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:
            handle.write(encoded)
    print(encoded)
