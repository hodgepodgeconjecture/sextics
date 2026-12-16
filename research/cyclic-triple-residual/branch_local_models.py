"""Exact algebra behind the branch-divisor cohomology argument.

The geometric deductions (A2 normal form, rational singularities, Koszul
vanishing, and the support filtration) are stated separately in the note.
"""
import json
from pathlib import Path

import sympy as s
import yaml

ROOT = Path(__file__).resolve().parent
X, x, w, y, a, b = z = s.symbols('X0 X1 X2 Y0 Y1 Y2')
base = (X,x,y,a,b)
record = yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
F = s.sympify(record['F'])
A = s.sympify(record['A'])
assert record['q'] == 1 and A == X**3*y**3
B = X**3+X*a*b+x*y*a
beta = s.Rational(5,7)*B
C = s.expand(F.subs(w,0))
Delta = s.expand(beta**2-4*C)
assert s.expand(F-w**6-beta*w**3-C) == 0
assert s.expand(F-(w**3+beta/2)**2+Delta/4) == 0
assert s.expand(F.subs(w,0)-C) == 0
assert s.expand(F-C-w**3*(w**3+beta)) == 0
assert s.expand(s.diff(F,w)-3*w**2*(2*w**3+beta)) == 0
for t in base:
    assert s.expand(s.diff(F,t).subs(w,0)-s.diff(C,t)) == 0
    assert s.rem(s.diff(F,t)+s.diff(Delta,t)/4,2*w**3+beta,w) == 0
    for u in base:
        assert s.expand(s.diff(B,t)*s.diff(Delta,u)-s.diff(B,u)*s.diff(Delta,t)
                        +4*(s.diff(B,t)*s.diff(C,u)-s.diff(B,u)*s.diff(C,t))) == 0

c = s.symbols('c')
local = []
for which in ['x_zero','y_zero']:
    solved = y if which == 'x_zero' else x
    transverse = (X,x,a) if which == 'x_zero' else (X,y,a)
    substitution = {b:1,solved:c}
    reduced_terms = {}
    for exp, coefficient in s.Poly(s.expand(C.subs(substitution)),*transverse).terms():
        coefficient = s.rem(coefficient,c**6+1,c)
        if coefficient:
            reduced_terms[exp] = coefficient
    order = min(map(sum,reduced_terms))
    assert order >= 3
    center = {b:1,solved:c,**{t:0 for t in transverse}}
    gradient = s.diff(C,solved).subs(center)
    assert s.expand(gradient-6*c**5) == 0
    other = x if which == 'x_zero' else y
    assert s.expand(B.subs(substitution)-(X**3+a*(X+c*other))) == 0
    # The quadratic part has rank two. On its kernel, the cubic is X^3.
    quadratic = a*(X+c*other)
    hessian = s.hessian(quadratic,transverse)
    assert hessian.rank() == 2
    assert s.expand((X**3+a*(X+c*other)).subs({a:0,other:-X/c})-X**3) == 0
    local.append({'type':which,'point':'X0=Y1=0, Y2=1, '+str(solved)+'=c, c^6=-1',
                  'C_gradient_in_solved_coordinate':str(gradient),
                  'first_possible_coordinate_correction_order':order,
                  'branch_three_jet':str(X**3+a*(X+c*other)),
                  'quadratic_rank':2,'cubic_on_kernel':'X0^3'})

F0 = s.Poly(s.expand(7*F.subs(X,0)),x,w,y,a,b)
diagonal = 7*(x**6+w**6+y**6+a**6+b**6)
mixed = s.Poly(F0.as_expr()-diagonal,x,w,y,a,b)
bounds = {str(t):sum(abs(int(coefficient))*exp[j] for exp,coefficient in mixed.terms())
          for j,t in enumerate((x,w,y,a,b))}
assert all(value < 42 for value in bounds.values())
target_exp = (3,0,0,3,0,0)
assert s.Poly(A,*z).coeff_monomial(target_exp) == 1
assert all(s.Poly(t*s.diff(F,u),*z).coeff_monomial(target_exp) == 0 for t in z for u in z)
assert s.expand(F.subs({y:-y,a:-a,b:-b}, simultaneous=True)-F) == 0
assert s.expand(A.subs({y:-y,a:-a,b:-b}, simultaneous=True)+A) == 0

result = {
    'protected_target_binding':'PASS',
    'norm_and_discriminant_factorizations':'PASS',
    'smoothness_transfer_gradient_identities':'PASS',
    'same_branch_surface_for_C_and_Delta':'PASS',
    'local_models':local,
    'coordinate_hyperplane_gradient_bounds':bounds,
    'diagonal_gradient_coefficient':42,
    'nonzero_degree_six_Jacobian_class':'PASS',
    'source_parity':'odd numerator; invariant residue',
    'scope':'Exact polynomial identities for the accompanying geometric proof, not a Lean certificate.'
}
(ROOT/'branch-local-models.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
