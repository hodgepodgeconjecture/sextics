"""Exact generic boundary charts for the other two Fermat-line pairings.

These are local boundary calculations.  They neither resolve the entire
norm-line surface nor identify its full Gysin image.  Output is exclusive.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent


def initials(polynomial, S, T, eps):
    p = sp.Poly(sp.expand(polynomial), S, T)
    orders, result = [], []
    for j in range(7):
        q = sp.Poly(p.coeff_monomial(S**(6-j)*T**j), eps)
        n = min(ex[0] for ex, coefficient in q.terms() if coefficient != 0)
        orders.append(n)
        result.append(sp.expand(q.nth(n)))
    return orders, result


def main():
    X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    record = yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    F = sp.sympify(record['F'])
    assert record['q'] == 1 and sp.sympify(record['A']) == X**3*y**3
    k = sp.Rational(5, 7)
    beta = k*(X**3+X*a*b+x*y*a)
    C = sp.expand(F.subs(w, 0))
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    S, T, eps = sp.symbols('S T epsilon')
    r, s = sp.symbols('r s', nonzero=True)
    v0, v1, v2, E, H, K, P, Q = sp.symbols('v0 v1 v2 E H K P Q')

    # Pairing (x,y),(a,b).  The kernel direction X0=T is nonzero here.
    line1 = {X:eps*T+eps**2*E*S, x:(r+eps**3*P)*S+eps**3*Q*T,
             y:S, a:(s+eps**3*K)*T+eps*H*S, b:T}
    u1 = eps*(v0*S**2+v1*S*T+v2*T**2)
    restricted1 = sp.expand(C.subs(line1)-(r**6+1)*S**6-(s**6+1)*T**6)
    orders1, initial1 = initials(u1**3-restricted1, S, T, eps)
    assert orders1 == [3, 3, 3, 3, 2, 1, 3]
    solved1 = {H:-k*r/(6*s**2), E:k*r/(12*s**3),
               P:v0**3/(6*r**5), Q:v0**2*v1/(2*r**5), K:v2**3/(6*s**5)}
    residual1 = [sp.factor(q.subs(solved1)) for q in initial1]
    c = sp.Rational(11, 216)*k**3*r**3/s**3
    assert residual1[2] == 3*v0*(v0*v2+v1**2)
    assert sp.cancel(residual1[3]-(v1**3+6*v0*v1*v2+c)) == 0
    assert all(residual1[j] == 0 for j in (0, 1, 4, 5, 6))
    # Three lines v0=0, v1^3=-c; three rational conics
    # v0*v2+v1^2=0, v1^3=c/5.  Each generic point is smooth.
    two = sp.Matrix([3*v0*(v0*v2+v1**2), v1**3+6*v0*v1*v2+c])
    line_minor = sp.factor(two.jacobian((v0, v1)).det().subs(v0, 0))
    conic_minor = sp.factor(two.jacobian((v1, v2)).det().subs(v2, -v1**2/v0))
    assert line_minor == 9*v1**4 and conic_minor == 45*v0**2*v1**2
    # At the cuspidal point S=z=0, beta has a nonzero epsilon derivative.
    beta1 = sp.Poly(sp.expand(beta.subs(line1).subs({S:0, T:1})), eps)
    assert sp.expand(beta1.nth(1)-k*s) == 0

    # Pairing (x,a),(y,b), the component where u2 vanishes faster.
    # Weights u0,u1=2 and the kernel coefficient of X0=3 are forced by
    # the quadratic C-term, which cannot be dropped from the incidence.
    A, G, N = sp.symbols('A G N')
    line2 = {X:eps**3*E*S+eps**6*G*T,
             x:(r+eps**6*P)*S+eps**3*Q*T,
             y:(s+eps**15*K)*T+eps**12*H*S, a:S, b:T}
    u2 = eps**2*(A*S**2+S*T)+eps**5*N*T**2
    restricted2 = sp.expand(C.subs(line2)-(r**6+1)*S**6-(s**6+1)*T**6)
    orders2, initial2 = initials(u2**3-restricted2, S, T, eps)
    assert orders2 == [6, 3, 6, 6, 9, 12, 15]
    expected2 = [A**3-6*r**5*P, -6*r**5*Q-k*r*E,
                 3*A-15*r**4*Q**2-k*r*G-k*E*Q,
                 1-k*s*E**2, 3*N-2*k*s*E*G,
                 3*N**2-6*s**5*H-k*s*G**2, N**3-6*s**5*K]
    assert all(sp.expand(a-b) == 0 for a, b in zip(initial2, expected2))
    solved2 = {P:A**3/(6*r**5), Q:-k*E/(6*r**4),
               G:3*A/(k*r)-k*E**2/(4*r**5)}
    solved2[N] = 2*k*s*E*solved2[G]/3
    solved2[H] = sp.cancel((3*solved2[N]**2-k*s*solved2[G]**2)/(6*s**5))
    solved2[K] = sp.cancel(solved2[N]**3/(6*s**5))
    for j, eq in enumerate(initial2):
        if j != 3:
            assert sp.cancel(eq.subs(solved2, simultaneous=True)) == 0
    determinant2 = sp.factor(sp.Matrix(initial2).jacobian((P, Q, G, E, N, H, K)).det())
    assert determinant2 != 0 and len(sp.Poly(determinant2, E, r, s).terms()) == 1

    R, Z, z = sp.symbols('R Z z')
    exchange2 = z**3-3*u2*z+beta.subs(line2)
    scaled2 = sp.Poly(sp.expand(exchange2.subs({S:eps**3*R, T:1, z:eps**2*Z})), eps)
    assert all(scaled2.nth(j) == 0 for j in range(6))
    exceptional2 = sp.expand(scaled2.nth(6).subs(solved2, simultaneous=True))
    assert sp.cancel(exceptional2-(Z**3+k*r*s*R**2+k*s*solved2[Q]*R)) == 0
    # Completing the square gives a fixed j=0 elliptic curve.  Its
    # constant term is nonzero since E^2=1/(k*s), r*s != 0.
    fixed_cubic = -4*k*r*s*Z**3+(k*s*solved2[Q])**2
    assert sp.cancel((2*k*r*s*R+k*s*solved2[Q])**2
                     - fixed_cubic-4*k*r*s*exceptional2) == 0
    fixed_discriminant = sp.factor(sp.discriminant(fixed_cubic, Z))
    assert fixed_discriminant != 0

    # The other generic component has u2!=0.  Verify its incidence too,
    # before extracting the D4 transverse initial equation.
    line3 = {X:eps**3*E*S+eps**6*G*T,
             x:(r+eps**6*P)*S+eps**3*Q*T,
             y:(s+eps**6*K)*T+eps**6*H*S, a:S, b:T}
    u3 = eps**2*(v0*S**2+v1*S*T+T**2)
    restricted3 = sp.expand(C.subs(line3)-(r**6+1)*S**6-(s**6+1)*T**6)
    orders3, initial3 = initials(u3**3-restricted3, S, T, eps)
    assert orders3 == [6, 3, 6, 6, 6, 6, 6]
    assert sp.expand(initial3[4]-3*v0-3*v1**2) == 0
    assert sp.expand(initial3[3]-v1**3-6*v0*v1+k*s*E**2) == 0
    # With v0=-v1^2 and E^2=-5*v1^3/(k*s), the remaining five
    # equations solve triangularly; at a generic point E*v1 is nonzero.
    determinant3 = sp.factor(sp.Matrix(initial3).jacobian((P, Q, G, E, v0, H, K)).det())
    assert determinant3 != 0 and len(sp.Poly(determinant3, E, r, s).terms()) == 1
    V, tau = sp.symbols('V tau')
    leading_D4 = Z**3-3*V**2*Z+k*r*s*R**2
    scaled3 = sp.Poly(sp.expand((z**3-3*u3*z+beta.subs(line3)).subs(
        {S:tau**3*R, T:1, z:tau**2*Z, eps:tau**2*V}, simultaneous=True)), tau)
    assert all(scaled3.nth(j) == 0 for j in range(6))
    assert sp.expand(scaled3.nth(6)-leading_D4) == 0
    assert sp.discriminant(Z**3-3*V**2*Z, Z) == 108*V**6

    return {
        'protected_target_binding': 'PASS',
        'pairing_x_y__a_b': {
            'line_count': 36, 'incidence_valuations': orders1,
            'initial_equations': list(map(str, initial1)),
            'solved_variables': {str(key):str(val) for key, val in solved1.items()},
            'residual_tangent_equations': list(map(str, two)),
            'generic_exceptional_components': '3 rational lines and 3 rational conics',
            'line_smoothness_minor': str(line_minor), 'conic_smoothness_minor': str(conic_minor),
            'exchange_smoothing_epsilon_derivative': str(k*s),
            'conclusion': 'Exchange total space is smooth over these generic exceptional points.',
        },
        'pairing_x_a__y_b_small_u2': {
            'line_count': 36, 'incidence_valuations': orders2,
            'initial_equations': list(map(str, initial2)),
            'solved_variables': {str(key):str(val) for key, val in solved2.items()},
            'remaining_constant_equation': 'k*s*E^2=1',
            'jacobian_determinant': str(determinant2),
            'exceptional_curve_equation': str(exceptional2),
            'fixed_weierstrass_cubic': str(fixed_cubic),
            'fixed_discriminant': str(fixed_discriminant),
            'conclusion': 'A fixed smooth elliptic curve over the rational A-parameter; h20=0.',
        },
        'pairing_x_a__y_b_other_component': {
            'incidence_valuations': orders3,
            'initial_equations': list(map(str, initial3)),
            'jacobian_determinant': str(determinant3),
            'generic_weighted_transverse_equation': str(leading_D4),
            'scope': 'Generic u2-nonzero component only; intersection points are not resolved here.',
        },
        'checks': 'PASS: exact polynomial identities over Q(r,s), with r^6=s^6=-1',
        'scope': ('Generic displayed exceptional components only. Further infinitely near points, '
                  'other norm-line singularities, the full resolved H20, and the protected '
                  'HasCertificate statement remain open. No target certificate is claimed.'),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = main()
    text = json.dumps(report, indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:
            handle.write(text)
    print(text)
