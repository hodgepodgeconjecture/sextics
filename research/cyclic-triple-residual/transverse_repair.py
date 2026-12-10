"""Exact symbolic change from three currents to transverse repair freedom."""
import json
from pathlib import Path
import sympy as s

x,d,K=s.symbols('xi delta K',nonzero=True)
rho=s.Function('rho')(x,d,K);cs=s.Function('cs')(x,d,K)
U=s.Function('U')(x,d,K);V=s.Function('V')(x,d,K);g=s.Function('g')(x,d,K)
J=1/(6*x**5);Js=-K**3/(18*x**8);a=K**3/(6*x**2)
B=Js/3-J*cs/(18*d)
f=rho*K**3/(2*x**3)-s.diff(rho*a,x)-s.diff(rho*cs,d)
# Densities rho*b^xi, rho*b^delta, rho*b^K in the new coordinates.
densities=[J*(rho*a+U)/3,J*(rho*cs+V)/3,J*g/3]
residual=sum(s.diff(q,v) for q,v in zip(densities,(x,d,K)))/rho-J*(cs+V/rho)/(18*d)-B
equation=s.diff(g,K)+s.diff(U,x)-5*U/x+s.diff(V,d)-V/(6*d)-f
assert s.simplify(3*rho*residual/J-equation)==0
Ug=s.Function('Ug')(x,d,K);Vg=s.Function('Vg')(x,d,K);G=s.Function('G')(x,d,K)
gauged=equation.subs({U:x**5*Ug,V:x**5*Vg,g:x**5*G}).doit()/x**5
expected=s.diff(G,K)+s.diff(Ug,x)+s.diff(Vg,d)-Vg/(6*d)-f/x**5
assert s.simplify(gauged-expected)==0
# The two lifted parameter operators preserve K-exact functions.
q=s.Function('q')(x,d,K)
for par,weight in [(x,5/x),(d,1/(6*d))]:
    assert s.simplify(s.diff(s.diff(q,K),par)-weight*s.diff(q,K)-s.diff(s.diff(q,par)-weight*q,K))==0
report={'checks':{'original_twisted_divergence_equivalence':'PASS',
                  'rational_xi_weight_removed':'PASS','relative_exact_terms_preserved':'PASS'},
        'ungauged_equation':'D_K(g)+(D_xi-5/xi)(U)+(D_delta-1/(6*delta))(V)=f',
        'gauged_equation':'D_K(G)+D_xi(Ug)+(D_delta-1/(6*delta))(Vg)=f/xi^5',
        'scope':'Exact reformulation of the existing three-endpoint-current equation; no rational solution or protected certificate asserted.'}
Path(__file__).with_name('transverse-repair.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
