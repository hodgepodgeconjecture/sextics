"""Universal exact checks for character-preserving three-current descent.
These check algebraic interfaces, not existence of a target current.
"""
import json
from pathlib import Path
import sympy as s
x=s.symbols('x0:3');D=s.Function('Delta')(*x)
def nab(i,f):return s.diff(f,x[i])-s.diff(D,x[i])*f/(6*D)
f=s.Function('f')(*x)
for i in range(3):
 for j in range(3):assert s.simplify(nab(i,nab(j,f))-nab(j,nab(i,f)))==0
# In E[r]/(r^6-Delta), P(f)=Tr(r*f)/6 sends r^5 to Delta
# and all other basis powers to zero. Derivations preserve each character.
for power in range(6):
 a=s.Function('a'+str(power))(*x)
 for i in range(3):
  projected=D*a if power==5 else s.Integer(0)
  projected_derivative=D*(s.diff(a,x[i])+s.Rational(power,6)*s.diff(D,x[i])*a/D) if power==5 else s.Integer(0)
  assert s.simplify(nab(i,projected)-projected_derivative)==0
# A skew potential supplies a zero-divergence change of current.
p01,p02,p12=[s.Function(n)(*x) for n in ['p01','p02','p12']]
b=[nab(1,p01)+nab(2,p02),-nab(0,p01)+nab(2,p12),-nab(0,p02)-nab(1,p12)]
assert s.simplify(sum(nab(i,b[i]) for i in range(3)))==0
# Nonconstant averaging weights produce an extra differential term.
w=s.Function('weight')(*x);v=[s.Function('v'+str(i))(*x) for i in range(3)]
assert s.simplify(sum(nab(i,w*v[i]) for i in range(3))-w*sum(nab(i,v[i]) for i in range(3))-sum(s.diff(w,x[i])*v[i] for i in range(3)))==0
z=s.Symbol('z')
assert s.rem(sum(z**((-j)%6) for j in range(6)),s.cyclotomic_poly(6,z),z)==0
# For a rational horizontal intertwiner g between two Kummer connections,
# d(log g)=(d(log D1)-d(log D2))/6, hence d(g^6*D2/D1)=0.
g,gp,d1,d1p,d2,d2p=s.symbols('g gp d1 d1p d2 d2p',nonzero=True)
expr=6*g**5*gp*d2/d1+g**6*d2p/d1-g**6*d2*d1p/d1**2
assert s.factor(expr.subs(gp,g*(d1p/d1-d2p/d2)/6))==0
report={'checks':{'flat_connection_9_commutators':'PASS','weighted_trace_18_basis_derivatives':'PASS','skew_potential_divergence':'PASS','variable_weight_defect':'PASS','ordinary_character_trace_zero':'PASS','horizontal_intertwiner_obstruction':'PASS'},'scope':'Universal algebraic identities in characteristic zero with nonzero discriminant. No current, sheetwise horizontal identification, global trace, or target certificate constructed.'}
Path(__file__).with_name('character-current-descent.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
