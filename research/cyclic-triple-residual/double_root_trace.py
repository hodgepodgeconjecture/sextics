"""Nine-equation ordinary double-root presentation for the source-pole trace.
Not a completed trace or certificate. Export adds a partial localization.
"""
import argparse,json
from pathlib import Path
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model
p=argparse.ArgumentParser();p.add_argument('--export-input');p.add_argument('--prime',type=int,default=13);p.add_argument('--parametrize',action='store_true');p.add_argument('--normalize-root',action='store_true');p.add_argument('--ordinary-only',action='store_true');p.add_argument('--no-localization',action='store_true');args=p.parse_args()
assert not (args.ordinary_only and args.no_localization)
ROOT=Path(__file__).resolve().parent
model()
t,u,F,G=s.symbols('t u F G');zz=s.symbols('z0:4')
Z=sum(zz[j]*t**j for j in range(4));Delta=s.discriminant(Z,t)
factor=s.Poly((t-u)**2*(F*t+G),t);sub={zz[j]:factor.nth(j) for j in range(4)}
curvature=2*(F*u+G)
for j in range(4):
 assert s.expand(s.diff(Delta,zz[j]).subs(sub)+curvature**3*u**j/2)==0
raw,_,_=build('X1');x=s.symbols('xi a b c d e f z');xi,a,b,c,d,e,f,z=x
old=[xi,a,b,c,d,e,f,1,1,2,z]
Q=[s.expand(sum(co*s.prod(v**n for v,n in zip(old,ex)) for co,ex in q)) for q in raw]
Z=z+d*t+e*t*t+f*t**3;D=s.discriminant(Z,t)
R=Z.subs(t,u);Rp=s.diff(Z,t).subs(t,u);Rpp=s.diff(Z,t,2).subs(t,u)
eqs=Q+[R,Rp];variables=x+(u,)
point=dict(zip(variables,[9,10,12,3,6,8,3,1,10]));prime=13
assert all(int(q.subs(point))%prime==0 for q in eqs)
J9=s.Matrix(eqs).jacobian(variables).subs(point)
J8=s.Matrix(Q+[D]).jacobian(x).subs(point)
det9=int(J9.det())%prime;det8=int(J8.det())%prime;curv=int(Rpp.subs(point))%prime
assert curv and det9 and det9==(-2*det8*pow(curv*curv,-1,prime))%prime
report={'variables':9,'equations':9,'equation_degrees':[s.Poly(q,*variables).total_degree() for q in eqs],
'checks':{'universal_discriminant_gradient_identity':'PASS','actual_double_root_witness':'PASS','Jacobian_comparison':'PASS'},
'witness':{'prime':13,'point':list(point.values()),'Z_second_derivative':curv,'Jacobian_8':det8,'Jacobian_9':det9},
'ordinary_source_pairing':'4*Z_dot/(w^2*(Z_second_derivative)^3*(Z_xi)^2)',
'scope':'Finite ordinary double roots only. Roots at infinity, triple roots, endpoint singularities and the holomorphic remainder remain separate. No trace evaluated.'}
factor_sub={d:F*u*u-2*G*u,e:G-2*F*u,f:F,z:G*u*u}
param_vars=(xi,a,b,c,F,G,u)
param_eqs=[s.expand(q.subs(factor_sub,simultaneous=True)) for q in Q]
param_point=dict(zip(param_vars,[9,10,12,3,3,3,10]))
assert all(int(q.subs(param_point))%13==0 for q in param_eqs)
param_det=int(s.Matrix(param_eqs).jacobian(param_vars).subs(param_point).det())%13
assert param_det
# The factor Jacobian agrees with the nine-equation Jacobian in these orders.
assert param_det==det9
M8=s.Matrix(Q).jacobian(x).col_join(s.Matrix([[1]+[0]*7]))
Mdet=int(M8.subs(point).det())%13
A=s.Poly((1+b*t)**3*(xi+a*t)**3,t)
Minv=M8.subs(point).applyfunc(lambda v:int(v)%13).inv_mod(13)
xi_direction=Minv*s.Matrix([0]*7+[1])
source_direction=Minv*s.Matrix([int((7*A.nth(j)).subs(point))%13 for j in range(7)]+[0])
Dgrad=s.Matrix([[s.diff(D,v).subs(point) for v in x]])
Zgrad=s.Matrix([[s.diff(R,v).subs(point) for v in x]])
Dxi=int((Dgrad*xi_direction)[0])%13
Ddot=int((Dgrad*source_direction)[0])%13
Zxi=int((Zgrad*xi_direction)[0])%13
Zdot=int((Zgrad*source_direction)[0])%13
w=(2*point[z]+5*pow(7,-1,13))%13
assert Dxi and w and Mdet
assert det8==Dxi*Mdet%13
assert param_det==(-2*Mdet*Dxi*pow(curv*curv,-1,13))%13
pair_original=-2*Ddot*pow(w*w*Dxi*Dxi,-1,13)%13
pair_root=4*Zdot*pow(w*w*curv**3*Zxi**2,-1,13)%13
assert pair_original==pair_root
Psi=s.Matrix(param_eqs).jacobian(param_vars).subs(param_point)
C=Psi.copy();C[:,0]=s.Matrix([int((7*A.nth(j)).subs(param_point))%13 for j in range(7)])
Cdet=int(C.det())%13
motion=Cdet*pow(param_det,-1,13)%13
assert motion==(-Ddot*pow(Dxi,-1,13))%13
pair=(-4*Mdet*Cdet*pow(w*w*curv**2*param_det**2,-1,13))%13
assert pair==pair_original==6
report['moving_branch_check']={'xi_source_motion':motion,'original_M_determinant':Mdet,'source_Cramer_determinant':Cdet,'Delta_xi':Dxi,'Delta_dot':Ddot,'Z_xi':Zxi,'Z_dot':Zdot,'w':w,'pairing_residue':pair,'status':'PASS'}
report['factor_parameterization']={'variables':7,'equations':7,'degrees':[s.Poly(q,*param_vars).total_degree() for q in param_eqs],'witness':list(param_point.values()),'Jacobian_determinant_mod_13':param_det}
aa,bb,cc,P,R,h=s.symbols('aa bb cc P R h')
normal_vars=(xi,aa,bb,cc,P,R,h)
normal_values=[xi,aa,bb,cc,R-2*P,P-2*R,R,1,1,2,P]
normal_eqs=[]
for j,q in enumerate(raw):
 terms=[]
 for co,ex in q:
  hp=j-ex[1]-ex[2]-ex[3]-ex[4]-2*ex[5]-3*ex[6]
  assert hp>=0
  terms.append(co*h**hp*s.prod(v**n for v,n in zip(normal_values,ex)))
 normal_eqs.append(s.expand(sum(terms)))
# Equality of the full characteristic-zero equations on the overlap h=u!=0.
normal_sub={aa:a*u,bb:b*u,cc:c*u,P:G*u*u,R:F*u**3,h:u}
assert all(s.expand(nq.subs(normal_sub,simultaneous=True)-u**j*pq)==0
           for j,(nq,pq) in enumerate(zip(normal_eqs,param_eqs)))
normal_point=dict(zip(normal_vars,[9,9,3,4,1,10,10]))
assert all(int(q.subs(normal_point))%13==0 for q in normal_eqs)
normal_det=int(s.Matrix(normal_eqs).jacobian(normal_vars).subs(normal_point).det())%13
assert normal_det==-pow(10,13,13)*param_det%13
report['root_normalization']={'equation_overlap_identity':'PASS','witness':list(normal_point.values()),'Jacobian_determinant_mod_13':normal_det,'degrees':[s.Poly(q,*normal_vars).total_degree() for q in normal_eqs],'scope':'The h!=0 overlap omits the original root u=0; h=0 may add boundary points.'}
(ROOT/'double-root-trace.json').write_text(json.dumps(report,indent=2)+'\n')
if args.export_input:
 assert s.isprime(args.prime) and args.prime not in [2,3,7]
 inv=s.Symbol('inv');vs=(inv,)+variables
 fs=eqs+[s.expand(inv*xi*(14*z+5)*Rpp-1)]
 if args.parametrize:
  vs=(inv,)+param_vars
  fs=param_eqs+[s.expand(inv*xi*(14*G*u*u+5)*(F*u+G)-1)]
 if args.normalize_root:
  vs=(inv,)+normal_vars
  fs=normal_eqs+[s.expand(inv*h*xi*(14*P+5)*(P+R)-1)]
  if args.ordinary_only:fs[-1]=s.expand(inv*(P+R)-1)
 elif args.ordinary_only:
  raise ValueError('--ordinary-only requires --normalize-root')
 if args.no_localization:
  vs=vs[1:];fs=fs[:-1]
 Path(args.export_input).write_text(','.join(map(str,vs))+'\n'+str(args.prime)+'\n'+',\n'.join(str(s.Poly(q,*vs).as_expr()).replace('**','^') for q in fs)+'\n')
print(json.dumps(report,indent=2))
