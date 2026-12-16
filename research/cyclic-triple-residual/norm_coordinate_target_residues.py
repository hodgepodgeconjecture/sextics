"""Eighteen global numerator sections with full target boundary residue rank.

The sections are honest degree-14 Plucker/norm sections. Their local
residue matrix spans the target-character block found in the coordinate
boundary's Jacobian. This does NOT prove that the corresponding forms
are logarithmic on a complete resolution; that is a separate pole gate.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

from norm_boundary_residue_poles import polar

ROOT = Path(__file__).resolve().parent
l, h, V, r, Hc, theta, n = sp.symbols('l h V r Hc theta n')
k = sp.Rational(5, 7)


def section_values(line, uc):
    X, x, y, a, b = line
    def pl(left, right):
        return sp.expand(left[0]*right[1]-left[1]*right[0])
    return {'a': pl(X, y), 'e': pl(X, b), 'b': pl(x, b), 'f': pl(a, y),
            'p0': pl(y, b), 'HXy': polar(uc, X, y), 'UXX': polar(uc, X, X),
            'UXb': polar(uc, X, b), 'U0': polar(uc, b, b),
            'Uyy': polar(uc, y, y), 'Uxy': polar(uc, x, y), 'Uxx': polar(uc, x, x)}


def candidates():
    rows = []
    def add(label, factors):
        degree = sum(power*(1 if name in ('a', 'e', 'b', 'f', 'p0') else 2)
                     for name, power in factors.items())
        assert degree <= 14
        factors = dict(factors, p0=14-degree)
        rows.append({'label': label, 'factors': factors, 'degree': 14})
    for i, unit, bp in ((0, 'Uyy', 0), (2, 'Uxx', 0), (4, 'Uxx', 2)):
        add('even_HXy_'+str(i), {'HXy': 2, 'a': 6, unit: 1, 'b': bp})
    for i, units in ((0, {'Uyy': 2}), (2, {'Uyy': 1, 'Uxx': 1}), (4, {'Uxx': 2})):
        add('even_UXX_'+str(i), dict({'UXX': 1, 'a': 6}, **units))
    for i in (0, 2, 4):
        add('even_e_'+str(i), {'e': 2, 'a': 6, 'b': i})
    for i in (0, 2, 4):
        add('odd_f_'+str(i), {'f': 1, 'a': 8, 'b': i})
    for i, units in ((0, {'Uyy': 2}), (2, {'Uyy': 1, 'Uxx': 1}), (4, {'Uxx': 2})):
        add('odd_UXb_'+str(i+1), dict({'UXb': 1, 'a': 4, 'b': 1}, **units))
        add('odd_U0_'+str(i+1), dict({'U0': 1, 'a': 5, 'b': 1}, **units))
    assert len(rows) == 18
    return rows


def curve_reduce(expr):
    num, den = sp.cancel(expr).as_numer_denom()
    num = sp.rem(num, V**3-1-l**6, V)
    den = sp.rem(den, V**3-1-l**6, V)
    value = sp.cancel(num/den)
    assert not value.has(V)
    num, den = value.as_numer_denom()
    inv = sp.invert(den, r**6+1, r)
    return sp.factor(sp.rem(num*inv, r**6+1, r))


def main():
    path = ROOT/'norm-coordinate-line-boundary.json'
    boundary = json.loads(path.read_text())
    row = boundary['chart']
    symbols = {name: sp.Symbol(name) for name in 'l h A B H Q M N V r theta n Hc'.split()}
    parse = lambda value: sp.sympify(value, locals=symbols)
    line = [[parse(v) for v in pair] for pair in row['line']]
    uc = [parse(v) for v in row['norm_coefficients']]
    solved = {sp.Symbol(name): parse(value) for name, value in row['normal_solution'].items()}
    values = section_values(line, uc)
    theta_n = {theta: l**6/(1+l**6), n: (Hc-3+l**12)/(l**6*(1+l**6))}
    leads, orders = {}, {}
    for key, value in values.items():
        polynomial = sp.Poly(value, h)
        order = min(ex[0] for ex, co in polynomial.terms() if co)
        leading = polynomial.nth(order).subs(solved, simultaneous=True).subs(theta_n, simultaneous=True)
        leads[key] = sp.cancel(leading)
        orders[key] = order
    assert orders == {'a': 0, 'e': 1, 'b': 0, 'f': 2, 'p0': 0, 'HXy': 1,
                      'UXX': 2, 'UXb': 2, 'U0': 2, 'Uyy': 0, 'Uxy': 0, 'Uxx': 0}
    # Norm residue: 49/(48600*r^12*l^6*h^2*Hc) dl dh.
    # Ordinary exchange cone blowup adds h^-1. Scaling S=lY,z=lW
    # adds l^-1, and omega_actual=omega_D/V. Thus a numerator with
    # leading h^2*c has logarithmic residue
    #   (49/48600)*c/(l^7*V) dl/Hc wedge omega_D (r^12=1).
    # Report P in the common frame V^2/(1+l^6)^2 dl/Hc wedge omega_D.
    rows = candidates()
    polynomials = []
    for candidate in rows:
        factors = candidate['factors']
        order = sum(power*orders[key] for key, power in factors.items())
        assert order == 2
        leading = sp.prod(leads[key]**power for key, power in factors.items())
        P = curve_reduce(leading*(1+l**6)**2/(l**7*V**3))
        assert sp.denom(P).is_number
        candidate.update({'h_order': order, 'residue_P': str(P)})
        polynomials.append(P)
    basis = []
    for i in (0, 2, 4):
        basis += [r**i*l**3, r**i*l**9, r**i*(Hc-3)*l**3]
    for i in (1, 3, 5):
        basis += [r**i*(Hc-3), r**i*l**6, r**i*l**12]
    assert len(basis) == 18
    monomials = sorted(set().union(*(set(sp.Poly(p, r, Hc, l).monoms()) for p in basis+polynomials)))
    def coefficients(poly):
        pp = sp.Poly(poly, r, Hc, l)
        return [pp.coeff_monomial(ex) for ex in monomials]
    basis_matrix = sp.Matrix.hstack(*(sp.Matrix(coefficients(p)) for p in basis))
    residue_matrix = sp.Matrix.hstack(*(sp.Matrix(coefficients(p)) for p in polynomials))
    transition, parameters = basis_matrix.gauss_jordan_solve(residue_matrix)
    assert parameters.rows == 0 and transition.rank() == 18
    assert basis_matrix*transition == residue_matrix
    determinant = sp.factor(transition.det())
    assert determinant != 0
    for P in polynomials:
        for (ir, ih, il), coefficient in sp.Poly(P, r, Hc, l).terms():
            assert (il+1+3*ir) % 6 == 4
    # Pointwise divisor tests: l^k, 1<=k<=14, and (Hc-3)l^k,
    # -2<=k<=5, span the j=2 space. Every displayed basis element
    # lies in that space and in the target character. Six r values
    # are separated by the quotient Q[r]/(r^6+1), which is reduced.
    assert sp.gcd(r**6+1, 6*r**5) == 1
    wanted = boundary['characters']['target_character_dimension_all_six_components']
    assert wanted == transition.rank() == 18
    return {'protected_target_sha256': boundary['protected_target_sha256'],
            'sections': {key: {'h_order': orders[key], 'leading_coefficient': str(leads[key])}
                         for key in leads},
            'candidates': rows, 'basis_P': list(map(str, basis)),
            'residue_transition_matrix': [[str(v) for v in row] for row in transition.tolist()],
            'residue_determinant': str(determinant), 'target_residue_rank': 18,
            'common_residue_frame': '(49/48600)*V^2/(1+l^6)^2 * dl/Hc wedge omega_D',
            'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in ('norm-coordinate-line-boundary.json', 'norm_boundary_residue_poles.py')},
            'checks': 'PASS: degree-14 section padding, exact h-leading terms, residue factors, full 18x18 rank, and every target symmetry weight.',
            'scope': 'Full rank only on the local target-character boundary/Jacobian block. The 18 global numerator sections still need a global pole audit before any residue-surjectivity or nonextension conclusion.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
