"""Exact transition identities between the three source-matching motion charts."""
import json
from pathlib import Path
import sympy as s
u=s.Matrix(s.symbols('u0:3'));v=s.Matrix(s.symbols('v0:3'));rhs=s.Matrix(s.symbols('s0:2'));W=u.cross(v)
pairs=[(0,1),(0,2),(1,2)];motions=[]
for pair in pairs:
 sol=s.Matrix([[u[i] for i in pair],[v[i] for i in pair]]).inv()*rhs
 vector=s.zeros(3,1)
 for i,a in enumerate(pair):vector[a]=sol[i]
 assert all(s.factor(a-b)==0 for a,b in zip(s.Matrix([u.dot(vector),v.dot(vector)]),rhs))
 motions.append(vector)
for i in range(3):
 free=next(j for j in range(3) if j not in pairs[i])
 for j in range(3):
  transition=s.factor((motions[j][free]-motions[i][free])/W[free])
  assert all(s.factor(motions[j][k]-motions[i][k]-transition*W[k])==0 for k in range(3))
q=s.symbols('q0:3');X=s.Function('X')(*q);D=s.Function('D')(*q);h=s.Function('h')(*q)
WW=s.Matrix([s.diff(X,z) for z in q]).cross(s.Matrix([s.diff(D,z) for z in q]))
assert s.simplify(sum(s.diff(h*WW[i],q[i])-WW[i]*s.diff(h,q[i]) for i in range(3)))==0
report={'checks':{'nine_rational_chart_transitions':'PASS','divergence_transition':'PASS'},'transition':'V_j=V_i+h_ij W; R_j=R_i-W(h_ij); g_j=g_i-h_ij','local_consequence':'Where W is nonzero and one motion chart and the source are regular, poles caused solely by another motion-chart minor have zero residues in the remaining differential.','scope':'No assertion of regularity at every boundary or global rational exactness.'}
Path(__file__).with_name('motion-chart-gluing.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
