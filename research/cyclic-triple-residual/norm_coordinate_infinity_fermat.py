"""Finite parameter chart at coordinate-line infinity and an adjacent D4 locus.

This does not close the new infinity chart's t=infinity attachment.
The generic adjacent Fermat-curve locus is smooth in the norm surface,
with a transverse rational D4 exchange singularity. No Lean claim.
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
L, W, t, A, B, H, Q, M, N, r, S, T, z = sp.symbols('L W t A B H Q M N r S T z')
k = sp.Rational(5, 7)


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    C, beta = F.subs(w, 0), k*(X**3+X*a*b+x*y*a)
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    line = [(1, 0), (L**11*t**5*H, r+L**12*t**6*Q), (0, 1),
            (L**5*t**2*B, L**9*t**3*A), (L, -L**2*t)]
    uc = (W, L**7*t*M, L**5*t**2*N)
    lm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in line)))
    u = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence = sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6), S, T)
    root = incidence.coeff_monomial(S**6)
    assert root.subs(L, 0) == W**3-1
    assert sp.diff(root, W) == 3*W**2
    exponents = (7, 5, 9, 10, 11, 12)
    initial = []
    for j, ee in enumerate(exponents, 1):
        value = sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/(L**ee*t**j))
        assert not value.as_numer_denom()[1].has(L, t)
        num, den = value.subs(L, 0).as_numer_denom()
        initial.append(sp.factor(sp.rem(num, W**3-1, W)/sp.rem(den, W**3-1, W)))
    solved = {A: (20-3*N*W**2*t/r)/(k*r), B: 3*N*W**2/(k*r),
              H: r**-5, Q: -1/(6*r**5), M: N*t/r-2/W**2}
    assert all(sp.cancel(initial[j].subs(solved, simultaneous=True)) == 0 for j in (0, 1, 2, 4, 5))
    assert sp.expand(initial[3]-3*(N**2*W-5)) == 0
    jac = sp.factor(sp.Matrix(initial).jacobian((A, B, H, Q, M, N)).det()
                    .subs(solved, simultaneous=True))
    assert jac == -16200*N*W**3*r**12/49
    ambient = [aa for j in (1, 3, 4) for aa in line[j]]+list(uc)
    volume = sp.factor(sp.Matrix(ambient).jacobian((L, t, A, B, H, Q, M, N, W)).det())
    assert volume == L**51*t**19
    canonical = sp.factor(volume/(3*W**2*L**sum(exponents)*t**21))
    assert canonical == 1/(3*L**3*W**2*t**2)

    # Exact overlap: first change line coordinates so X=S, y=T.
    # Old S=(S-l^2*h*T)/l, then l=L^-1 and h=L^3*t.
    old = json.loads((ROOT/'norm-coordinate-line-boundary.json').read_text())['chart']
    l, h, V = sp.symbols('l h V')
    symbols = {str(aa): aa for aa in (l, h, V, A, B, H, Q, M, N, r)}
    ol = [[sp.sympify(aa, locals=symbols) for aa in pair] for pair in old['line']]
    ou = [sp.sympify(aa, locals=symbols) for aa in old['norm_coefficients']]
    change = {l: 1/L, h: L**3*t, V: W/L**2,
              A: L**3*B+L**6*A, B: L**3*B,
              H: L**6*H, Q: L**6*(H+Q),
              M: 2*W*L**4+L**10*M, N: W*L**4+L**7*N+L**10*M}
    for oldpair, newpair in zip(ol, line):
        expr = (oldpair[0]*(S/l-l*h*T)+oldpair[1]*T).subs(change, simultaneous=True)
        assert sp.cancel(expr-newpair[0]*S-newpair[1]*T) == 0
    old_norm = ou[0]*(S/l-l*h*T)**2+ou[1]*(S/l-l*h*T)*T+ou[2]*T**2
    assert sp.cancel(old_norm.subs(change, simultaneous=True)-u) == 0

    # t=0 is the old boundary. Its ordinary cone blowup has discrepancy
    # -1; then use weights (2,5,5) in (L,R,Z).
    R, Z, eps, q = sp.symbols('R Z eps q')
    raw = sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T, 1))
    assert all(sum(ex) >= 3 for ex, co in sp.Poly(raw, t, S, z).terms() if co)
    first = sp.cancel(raw.subs({S: t*R, z: t*Z}, simultaneous=True)/t**3)
    weighted = sp.cancel(first.subs({L: eps**2, R: eps**5*R, Z: eps**5*Z}, simultaneous=True)/eps**15)
    assert not weighted.as_numer_denom()[1].has(eps, t)
    cubic = sp.expand(weighted.subs(eps, 0).subs(solved, simultaneous=True))
    expected = Z**3-3*W*R**2*Z+k*R**3+3*N*(W**2*R-Z)
    assert sp.expand(cubic-expected) == 0
    homogeneous = Z**3-3*W*R**2*Z+k*R**3+3*N*(W**2*R-Z)*q**2
    assert sp.diff(homogeneous, q) == 6*N*q*(R*W**2-Z)
    assert sp.rem(sp.expand(homogeneous.subs(Z, W**2*R)), W**3-1, W) == (k-2)*R**3
    assert sp.diff(homogeneous, Z).subs({R: 0, Z: 0, q: 1}) == -3*N
    disc = sp.discriminant(Z**3-3*W*Z+k, Z)
    assert sp.rem(disc, W**3-1, W) == 27*(4-k**2) != 0
    assert (2+5+5)-1-15 == -4
    old_bounds = all_forms(line, uc, (L, t), (-3, -2))[2]
    assert old_bounds == [(32, 9), (24, 4), (9, 1)]
    values = section_values(line, uc)
    orders = {key: tuple(min(ex[j] for ex, co in sp.Poly(value, L, t).terms() if co)
                        for j in range(2)) for key, value in values.items()}
    new_rows = [tuple((-3, -2)[j]+sum(power*orders[key][j] for key, power in row['factors'].items())
                      for j in range(2)) for row in candidates()]
    assert tuple(min(row[j] for row in new_rows) for j in range(2)) == (4, 0)

    # A separate generic adjacent locus: X=S, a=0 and
    # (x,y,b)=(rho,1,eta)*T, rho^6+1+eta^6=0, u=omega*S^2.
    c, d, e, f, g, eta, rho, omega, U, U1, U2 = sp.symbols('c d e f g eta rho omega U U1 U2')
    fl = [(1, 0), (c, d), (0, 1), (e, f), (g, eta)]
    flm = dict(zip((X, x, y, a, b), (aa*S+bb*T for aa, bb in fl)))
    fu = U*S**2+U1*S*T+U2*T**2
    fi = sp.Poly(sp.expand(fu**3-C.subs(flm)), S, T)
    fe = [fi.coeff_monomial(S**(6-j)*T**j) for j in range(7)]
    center = {c: 0, d: rho, e: 0, f: 0, g: 0, U: omega, U1: 0, U2: 0}
    fjac = sp.factor(sp.Matrix(fe).jacobian((c, d, e, f, U, U1, U2)).subs(center).det())
    ratio = sp.cancel(fjac/(k**2*rho**10*eta**4*omega**6))
    assert ratio in (sp.Integer(972), sp.Integer(-972))
    jet = {c: -eta**5/rho**5*g, d: rho,
           e: -15/(k*rho**5)*g**2, f: 15*eta**2/(k*rho**6)*g**2,
           U: omega, U1: 0, U2: -5/(omega**2*rho**4)*g**2}
    def reduce_fermat(value):
        num, den = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(sp.rem(num, rho**6+eta**6+1, rho), omega**3-1, omega))
    for ee in fe:
        poly = sp.Poly(sp.expand(ee.subs(jet, simultaneous=True)), g)
        assert all(reduce_fermat(poly.nth(j)) == 0 for j in range(3))
    fexchange = sp.expand((z**3-3*fu*z+beta.subs(flm)).subs(T, 1).subs(jet, simultaneous=True))
    fweighted = sp.Poly(sp.expand(fexchange.subs({g: eps**3*g, S: eps**2*R, z: eps**2*Z}, simultaneous=True)), eps)
    assert all(fweighted.nth(j) == 0 for j in range(6))
    leading = sp.factor(fweighted.nth(6))
    expected_leading = Z**3-3*omega*R**2*Z+k*R**3+15*eta**2/rho**5*g**2
    assert sp.expand(leading-expected_leading) == 0
    assert sp.rem(sp.discriminant(Z**3-3*omega*Z+k, Z), omega**3-1, omega) == 27*(4-k**2)
    assert (3+2+2)-1-6 == 0
    return {
        'protected_target_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'coordinate_infinity': {
            'line': [[str(aa) for aa in pair] for pair in line], 'norm_coefficients': list(map(str, uc)),
            'exact_overlap_from_original': {str(aa): str(bb) for aa, bb in change.items()},
            'root_equation': str(root), 'initial_equations': list(map(str, initial)),
            'normal_solution': {str(aa): str(bb) for aa, bb in solved.items()},
            'boundary_constraints': ['W^3=1', 'N^2*W=5', 'r^6=-1'],
            'normal_jacobian': str(jac), 'ambient_volume': str(volume), 'canonical': str(canonical),
            'weighted_exchange_cubic': str(homogeneous), 'binary_discriminant': str(27*(4-k**2)),
            'old_cover_bounds_after_both_blowups': [[2*aa-4, bb-1] for aa, bb in old_bounds],
            'new_cover_bounds_after_both_blowups': [[2*aa-4, bb-1] for aa, bb in new_rows],
            'new_surface_pg': 0,
            'pg_reason': 'The elliptic curve on the finite uniformizing cover is constant over the rational t-line. Its product has no holomorphic two-forms; the finite quotient and its smooth projective resolution likewise have pg=0. Resolving the remaining cyclic quotient curves adds ruled surfaces.',
            'pole_scope': 'The displayed orders are on the weighted L-chart cover. No claim of a full toric pole audit in the other quotient charts; it is unnecessary for the weight-four gate once their surfaces have pg=0.',
            'remaining_end': 't=infinity; the original V=0 endpoints were completed separately.'},
        'generic_fermat_locus': {
            'line': 'X=S, (x,y,b)=(rho,1,eta)*T, a=0, u=omega*S^2',
            'constraints': ['rho^6+1+eta^6=0', 'omega^3=1', 'rho*eta != 0'],
            'normal_free_parameters': ['g=b_S', 'eta=b_T'], 'normal_jacobian': str(fjac),
            'second_order_jet': {str(aa): str(bb) for aa, bb in jet.items()},
            'exchange_weighted_leading': str(leading), 'weights_g_S_z': [3, 2, 2],
            'classification': 'Transverse D4: a nonzero g^2 term plus a binary cubic with three distinct factors. Its crepant resolution has rational exceptional curves, giving ruled exceptional surfaces over the Fermat curve. Their pg is zero even though the base curve has positive genus.',
            'scope': 'Only rho*eta != 0 in the y=1 chart. eta=0, rho=0, and y=0 attachments need separate analysis. This jet does not resolve any of those points.'},
        'dependencies': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in ('norm-coordinate-line-boundary.json', 'norm_k3_parameter_ends.py', 'norm_coordinate_target_residues.py')},
        'checks': 'PASS: exact infinity overlap and divisions, finite normal Jacobian, fixed smooth cubic, cover valuations, generic Fermat Jacobian and true implicit two-jet, and nondegenerate D4 weighted leading form.',
        'scope': 'Partial completion at coordinate-line infinity and a generic adjacent rational-singularity family. The t=infinity attachment, special Fermat points, other old gaps, full boundary completeness, target Gysin, and Lean are unresolved.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
