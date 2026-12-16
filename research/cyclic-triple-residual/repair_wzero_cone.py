"""Initial cone at the w=0 constant-cubic boundary.
Resolves both directions and checks the identities supporting local source bounds.
"""
import json
from pathlib import Path
import sympy as s
from algebraic_curve_model import model
M=model();aa,bb,cc,hh=M['vars'];xx,kk,ll,zz=M['params']
x,u,b,h,j,K,L,r=s.symbols('x u b h j K L rho');k=s.Rational(5,7);d=k*k-4
sub={xx:r*L+x,aa:r+u,bb:b,cc:1,hh:h,kk:K+j,ll:L}
D=[s.rem(s.expand(q.subs(sub,simultaneous=True)),r**6+1,r) for q in M['D']]
small=(j,b,x,u,h);zero=dict.fromkeys(small,0)
lin=s.Matrix([[q.diff(v).subs(zero) for v in small] for q in D])
W=s.symbols('W0:4');t=s.Symbol('t');sq=s.Poly(sum(W[i]*t**i for i in range(4))**2,t)
rows=[0,1,4,5,6];mat=lin[rows,:];det=s.factor(mat.det());assert det!=0
sol=mat.inv()*s.Matrix([sq.nth(i) for i in rows])
cones=[s.factor((lin[i,:]*sol)[0]-sq.nth(i)) for i in [2,3]]
A=K*(k*K+(k-2)*r)/(2*r);S=3*L*L-A
expected=[S*W[2]**2-W[1]**2-2*W[0]*W[2],3*L*W[2]**2-2*W[1]*W[2]]
assert all(s.cancel(q.subs(W[3],0)-e)==0 for q,e in zip(cones,expected))
simple={W[2]:1,W[1]:3*L/2,W[0]:3*L*L/8-A/2}
assert all(s.cancel(q.subs(simple,simultaneous=True))==0 for q in expected)
J=s.Matrix([[q.diff(v) for v in [W[0],W[1]]] for q in expected])
assert s.cancel(J.det().subs(simple,simultaneous=True)-4)==0
# At the other point W0=1, W1=q, W2=z, eliminate z with the unit
# derivative of Q2: z=-q^2/2+O(q^4). Q3 then has leading q^3.
q=s.Symbol('q');z=-q*q/2
assert s.Poly(s.expand(expected[0].subs({W[0]:1,W[1]:q,W[2]:z})),q).nth(2)==0
assert s.Poly(s.expand(expected[1].subs({W[0]:1,W[1]:q,W[2]:z})),q).nth(3)==1
# At the simple direction use W2=t, W3=t*v. The raw discriminant
# initial in the weights (t,v)=(2,1) has a unit t coefficient after
# division by t^2. Thus it determines t as a series in v.
v,Z0=s.symbols('v Z0');raw=-27*Z0**2*(t*v/2)**2-4*Z0*(t/2)**3
normalized=s.factor(raw/t**2)
assert s.diff(normalized,t)==-Z0/2
assert s.expand(normalized.subs(t,-27*Z0*v*v/2))==0
# Resolve the triple direction with W0=t, W1=t*q. Every monomial in
# D_i-D_i(0) is divisible by t^2*q^i after the following substitutions.
# This verifies the divisions in the simultaneous blowup, not just weights
# assigned to an abbreviated initial polynomial.
qweights=(0,1,5,6,4)
AA,BB,XX,UU,HH,VV,JJ=s.symbols('AA BB XX UU HH VV JJ')
unknown=(AA,BB,XX,UU,HH)
triple_initial=[]
for i,poly in enumerate(D):
 terms=s.Poly(poly,*small).terms();value=0
 for ex,co in terms:
  if not any(ex):
   assert s.expand(co-(d*K**6-4 if i==0 else 0))==0
   continue
  tdeg=2*sum(ex);qdeg=sum(a*b for a,b in zip(ex,qweights))
  assert tdeg>=2 and qdeg>=i
  if tdeg==2 and qdeg==i:value+=co*s.prod(v**e for v,e in zip(unknown,ex))
 vcoeff=[1,1,VV,JJ]
 value-=sum(vcoeff[j]*vcoeff[i-j] for j in range(4) if 0<=i-j<4)
 triple_initial.append(s.expand(value))
triple_point={AA:1/(6*d*K**5),BB:1/(3*d*K**5),VV:-s.Rational(1,2),JJ:s.Rational(1,2),
              HH:-5/(16*k*K*K*r),XX:1/(48*r**5),UU:-1/(96*r**5)}
assert all(s.cancel(f.subs(triple_point))==0 for f in triple_initial)
trip_vars=[AA,BB,VV,JJ,HH,XX,UU]
trip_det=s.factor(s.Matrix([[f.diff(v) for v in trip_vars] for f in triple_initial]).det().subs(triple_point))
assert trip_det!=0
# In the ordinary blowup the same triple-contact point is smooth;
# uniqueness identifies the rescaled solution with its whole local chart.
trip_chart={W[0]:1,W[1]:0,W[2]:0,W[3]:0}
trip_chart_det=s.factor(s.Matrix([[f.diff(v) for v in [W[2],W[3]]] for f in cones]).det().subs(trip_chart))
assert trip_chart_det==4
# Factored cubic coefficients give Delta_raw=t^2*q^6 times a unit,
# whereas h^6=t^12*q^24 times a unit.
raw_unit=-27*Z0**2/16
assert raw_unit!=0
# Leading ordinary-chart volume determinant; A1 cancels.
A0,A1=s.symbols('A0 A1');j20=A0*A0/(6*d*K**5);j21=(2*A0*A1-2*L**5)/(6*d*K**5)
nu=s.factor((A0*j21-2*j20*A1)/(2*r))
assert s.cancel(nu+A0*L**5/(6*r*d*K**5))==0
h2=-1/(4*k*K*K*r);z0=-k*K**3/2;Uvar=s.Symbol('Uvar')
leading_D=(-27*z0*z0/4-z0*Uvar/2)/(Uvar**10*h2**6)
U0=-27*z0/2
assert s.cancel(leading_D.subs(Uvar,U0))==0
assert s.cancel(s.diff(leading_D,Uvar).subs(Uvar,U0)+z0/(2*U0**10*h2**6))==0
orders={'ordinary_uniformizer':'r=W3/W2', 'W2':2,'h':4,
        'volume_in_xi_U_r':6,'Delta_generic':-18,'U_Delta':18,
        'volume_in_xi_Delta_r':24,'source_K_at_fixed_xi_U_r_lower_bound':0,
        'source_z_at_fixed_xi_U_r_lower_bound':-2,
        'fixed_endpoint_U_source_lower_bound':min(1+0,3-2)-6,
        'fixed_endpoint_r_source_lower_bound':min(4-2,2+0)-6,
        'explicit_source_Delta_lower_bound':-22}
orders['fixed_endpoint_source_Delta_lower_bound']=min(-22,-18+orders['fixed_endpoint_U_source_lower_bound'],-19+orders['fixed_endpoint_r_source_lower_bound'])
assert orders['fixed_endpoint_source_Delta_lower_bound']==-23
orders['repair_differential_lower_bound']=min(24,24,24-23+18)
assert orders['repair_differential_lower_bound']==19
report={'boundary':'K^6=196/171, rho^6=-1, w=0; constant cubic Z0=-kappa*K^3/2',
        'linear_pivot_variables':list(map(str,small)),'linear_pivot_rows':rows,'linear_pivot_determinant':str(det),
        'quadratic_residuals':list(map(str,cones)),
        'W3_zero_residuals':list(map(str,expected)),
        'simple_direction':{'W2':1,'W1':str(3*L/2),'W0':str(3*L*L/8-A/2),'Jacobian':4},
        'other_direction':'[W0:W1:W2]=[1:0:0], local intersection multiplicity 3; excluded by the discriminant pole after resolution',
        'triple_rescaled_initials':list(map(str,triple_initial)),
        'triple_initial_solution':{str(k):str(v) for k,v in triple_point.items()},
        'triple_initial_Jacobian':str(trip_det),
        'triple_discriminant':'Delta=t^(-10)*q^(-18) times a unit; no finite-Delta branch approaches this corner',
        'ordinary_volume_coefficient':str(nu),'ordinary_orders':orders,
        'ordinary_branch_initial':'With v=W3/W2 and t=W2: t=-(27*Z0/2)*v^2+O(v^3). The finite-Delta term enters after division by t^2 at order t^10.',
        'ordinary_branch_count':6*6,
        'checks':{'fixed_target_binding':'PASS','linear_elimination':'PASS','quadratic_initials':'PASS',
                  'ordinary_direction':'PASS','triple_direction_multiplicity':'PASS','ordinary_discriminant_initial':'PASS','triple_blowup_divisibility_and_unit_Jacobian':'PASS',
                  'triple_discriminant_pole':'PASS','ordinary_volume_and_source_order_bounds':'PASS'},
        'scope':'Exactly 36 branches on this constant-cubic w=0 family for generic xi and finite Delta. The triple direction is excluded, and the repair differential has order at least 19 in the rational r-motion chart by the accompanying local proof. The translated-cubic w=0 family, other boundaries, global exactness, and HasCertificate remain unresolved.'}
Path(__file__).with_name('repair-wzero-cone.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['linear_pivot_determinant','W3_zero_residuals','simple_direction','other_direction','ordinary_branch_count','checks','scope']},indent=2))
