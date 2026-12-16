"""Independently compare the exported global differential with the actual
source-matching divergence, using original incidence Hessians at a good point.
This is a binding check, not a global exactness computation.
"""
import json
from functools import lru_cache
from pathlib import Path
import sympy as s
from global_exactness_model import construct,finite_binding
from source_root_chart import build
from line_exactness import compile_poly,derivative,evaluate,inverse,mv
M=construct();witness=finite_binding(M);p=witness['prime'];point=witness['original_point']
params=M['params'];unknown=M['unknown'];allvars=params+unknown
newpoint=[witness['parameters'][str(q)] for q in params]+witness['unknown_values']
@lru_cache(None)
def val(q):return evaluate(compile_poly(q,allvars),newpoint,p)%p
@lru_cache(None)
def gradient(q):
 poly=compile_poly(q,allvars)
 return tuple(evaluate(derivative(poly,j),newpoint,p)%p for j in range(len(allvars)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))%p
def contract(H,a,b):return sum(H[i][j]*a[i]*b[j] for i in range(len(a)) for j in range(len(b)))%p
J=[[val(q) for q in row] for row in M['J'].tolist()];Ji=inverse(J,p)
T=[[val(q) for q in row] for row in M['T'].tolist()];Ti=inverse(T,p)
source=[val(q) for q in M['source']];source_direction=mv(Ti,source,p)
grad=[val(q) for q in M['disc_grad']];cs=dot(grad,source_direction)
rho=witness['volume_density'];K=point[7];xi=point[0];c=point[3]
F0=K**3*pow(2*xi**3,-1,p)%p;a=K**3*pow(6*xi**2,-1,p)%p
parameter_data=[]
for j in [0,1]:
 direction=[int(i==j) for i in range(3)]+mv(Ji,[-val(q.diff(params[j])) for q in M['F']],p)
 Jp=[[dot(gradient(q),direction) for q in row] for row in M['J'].tolist()]
 Tp=[[dot(gradient(q),direction) for q in row] for row in M['T'].tolist()]
 trace=lambda A,B:sum(A[i][k]*B[k][i] for i in range(len(A)) for k in range(len(A)))%p
 rhop=rho*(direction[4]*pow(c,-1,p)+trace(Ti,Tp)-trace(Ji,Jp))%p
 Ap=[dot(gradient(q),direction) for q in M['source']]
 sp=mv(Ti,[(x-y)%p for x,y in zip(Ap,mv(Tp,source_direction,p))],p)
 gp=[dot(gradient(q),direction) for q in M['disc_grad']]
 csp=(dot(gp,source_direction)+dot(grad,sp))%p
 parameter_data.append((direction,rhop,csp))
ax=(K*K*pow(2*xi*xi,-1,p)*parameter_data[0][0][8]-K**3*pow(3*xi**3,-1,p))%p
recipe=(rho*F0-parameter_data[0][1]*a-rho*ax-parameter_data[1][1]*cs-rho*parameter_data[1][2])%p
# Independent route: differentiate the endpoint motion using original Q Hessians.
Q,D,Hess=build('X1');ev=lambda q:evaluate(q,point,p)%p
jac=[[ev(q) for q in row] for row in D]
hess=[[[ev(q) for q in row] for row in mat] for mat in Hess]
mi=inverse([row[:7] for row in jac],p);endpoints=[7,9,10]
dirs=[mv(mi,[-row[j] for row in jac],p)+[int(k==j) for k in range(7,11)] for j in endpoints]
x=s.symbols('xi a b c d e f k0 k1 k2 k3');t=s.Symbol('t')
A=s.Poly(7*(x[7]+x[2]*t)**3*(x[0]+x[1]*t)**3,t)
af=[compile_poly(A.nth(j),x) for j in range(7)]
ag=[[compile_poly(s.diff(A.nth(j),v),x) for v in x] for j in range(7)]
S=mv(mi,[ev(q) for q in af],p)+[0]*4
second={};mixed=[]
for i,vi in enumerate(dirs):
 mixed.append(mv(mi,[(sum(ev(ag[j][k])*vi[k] for k in range(11))-contract(hess[j],vi,S))%p for j in range(7)],p)+[0]*4)
 for j,vj in enumerate(dirs):second[i,j]=mv(mi,[-contract(h,vi,vj) for h in hess],p)+[0]*4
Delta=s.discriminant(x[10]+x[4]*t+x[5]*t*t+x[6]*t**3,t)
dg=[ev(compile_poly(s.diff(Delta,v),x)) for v in x]
dh=[[ev(compile_poly(s.diff(Delta,u,v),x)) for v in x] for u in x]
bg=[0]*11;bg[2]=pow(point[3],-1,p);bg[3]=-point[2]*pow(point[3]**2,-1,p)%p
bh=[[0]*11 for _ in range(11)];bh[2][3]=bh[3][2]=-pow(point[3]**2,-1,p)%p;bh[3][3]=2*point[2]*pow(point[3]**3,-1,p)%p
C=[[v[0] for v in dirs],[dot(dg,v) for v in dirs],[dot(bg,v) for v in dirs]]
Ci=inverse(C,p);motion=mv(Ci,[S[0],dot(dg,S),0],p)
assert pow(int(s.Matrix(C).det())%p,-1,p)==rho
assert S[0]==a and dot(dg,S)==cs
Divergence=0
for i in range(3):
 dC=[[second[i,j][0] for j in range(3)],
     [(contract(dh,dirs[i],dirs[j])+dot(dg,second[i,j]))%p for j in range(3)],
     [(contract(bh,dirs[i],dirs[j])+dot(bg,second[i,j]))%p for j in range(3)]]
 drhs=[mixed[i][0],(contract(dh,dirs[i],S)+dot(dg,mixed[i]))%p,0]
 dm=mv(Ci,[(a-b)%p for a,b in zip(drhs,mv(dC,motion,p))],p)
 Divergence=(Divergence+dm[i])%p
independent=rho*(F0-Divergence)%p
assert recipe==independent
report={'prime':p,'point':point,'volume_density':rho,'source_motion':motion,
        'motion_divergence':Divergence,'required_divergence':F0,
        'omega_coefficient_from_global_recipe':recipe,'omega_coefficient_from_original_Hessians':independent,
        'checks':{'inverse_coordinate_volume':'PASS','fixed_endpoint_source':'PASS',
                  'global_differential_matches_actual_repair':'PASS'},
        'scope':'Exact binding at one unit-denominator modular point. A nonzero differential value does not imply a nonzero de Rham class; exact differentials can be nonzero.'}
Path(__file__).with_name('global-exactness-binding.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
