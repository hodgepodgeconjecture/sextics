"""Test endpoint motions matching xi_s and Delta_s, with one component zero.
Exact F13 diagnostic at a smooth discriminant-zero incidence point.
"""
import itertools,json
from pathlib import Path
import sympy as s
from source_root_chart import build
from line_exactness import evaluate,inverse,mv,compile_poly
p=13
Q,D,H=build('X1')
x=s.symbols('xi a b c d e f k0 k1 k2 k3');xi,a,b,c,d,e,f,K,k1,L,z=x;t=s.Symbol('t')
point=[9,10,12,3,6,8,3,1,1,2,1]
ev=lambda q:evaluate(q,point,p)%p
assert all(ev(q)==0 for q in Q)
jac=[[ev(q) for q in row] for row in D]
hess=[[[ev(q) for q in row] for row in mat] for mat in H]
mi=inverse([row[:7] for row in jac],p)
endpoints=[7,9,10]
dirs=[]
for j in endpoints:
 dirs.append(mv(mi,[-row[j] for row in jac],p)+[int(k==j) for k in range(7,11)])
A=s.Poly(7*(K+b*t)**3*(xi+a*t)**3,t)
af=[compile_poly(A.nth(j),x) for j in range(7)]
ag=[[compile_poly(s.diff(A.nth(j),v),x) for v in x] for j in range(7)]
S=mv(mi,[ev(q) for q in af],p)+[0]*4
assert all(sum(row[k]*S[k] for k in range(11))%p==ev(q) for row,q in zip(jac,af))
def contraction(mat,u,v):return sum(mat[i][j]*u[i]*v[j] for i in range(11) for j in range(11))%p
second={};mixed=[]
for i,vi in enumerate(dirs):
 mixed.append(mv(mi,[(sum(ev(ag[j][k])*vi[k] for k in range(11))-contraction(hess[j],vi,S))%p for j in range(7)],p)+[0]*4)
 for j,vj in enumerate(dirs):second[i,j]=mv(mi,[-contraction(h,vi,vj) for h in hess],p)+[0]*4
Delta=s.discriminant(z+d*t+e*t*t+f*t**3,t)
dg=[ev(compile_poly(s.diff(Delta,v),x)) for v in x]
dh=[[ev(compile_poly(s.diff(Delta,u,v),x)) for v in x] for u in x]
dot=lambda u,v:sum(a*b for a,b in zip(u,v))%p
rhs=[S[0],dot(dg,S)]
results=[]
for pair in itertools.combinations(range(3),2):
 mat=[[dirs[j][0] for j in pair],[dot(dg,dirs[j]) for j in pair]]
 det=(mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0])%p
 if not det:results.append({'directions':list(pair),'status':'singular_chart'});continue
 inv=inverse(mat,p);V=mv(inv,rhs,p)
 assert mv(mat,V,p)==rhs
 divergence=0
 for pos,i in enumerate(pair):
  drhs=[mixed[i][0],(contraction(dh,dirs[i],S)+dot(dg,mixed[i]))%p]
  dmat=[[second[i,j][0] for j in pair],[(contraction(dh,dirs[i],dirs[j])+dot(dg,second[i,j]))%p for j in pair]]
  dv=mv(inv,[(v-w)%p for v,w in zip(drhs,mv(dmat,V,p))],p)
  divergence=(divergence+dv[pos])%p
 J=pow(6*point[0]**5,-1,p)
 required=point[7]**3*pow(2*point[0]**3,-1,p)%p
 residual=J*(required-divergence)*pow(3,-1,p)%p
 Js=-point[7]**3*pow(18*point[0]**8,-1,p)%p
 VJ=-5*pow(6*point[0]**6,-1,p)*S[0]%p
 assert residual==(Js-VJ-J*divergence)*pow(3,-1,p)%p
 results.append({'endpoint_indices':[endpoints[j] for j in pair],'determinant':det,'motion':V,'divergence':divergence,'required_divergence':required,'regular_residual':residual,'status':'tested'})
# Universal density defect, including explicit source dependence of J(s).
xx,kk,ss=s.symbols('xx kk ss',nonzero=True)
xxs=kk**3/(6*xx**2);density=1/(6*xx**5-3*ss*kk**3*xx**2)
explicit=s.diff(density,ss).subs(ss,0)
assert s.factor(explicit/(1/(6*xx**5))-kk**3/(2*xx**3))==0
# Cross-gradient freedom has zero divergence and preserves both functions.
coordinates=s.symbols('q0:3');X=s.Function('X')(*coordinates);DD=s.Function('D')(*coordinates)
gx=s.Matrix([s.diff(X,q) for q in coordinates]);gd=s.Matrix([s.diff(DD,q) for q in coordinates]);W=gx.cross(gd)
assert s.expand(W.dot(gx))==0 and s.expand(W.dot(gd))==0
assert s.simplify(sum(s.diff(W[i],coordinates[i]) for i in range(3)))==0
wp=s.Matrix([v[0] for v in dirs]).cross(s.Matrix([dot(dg,v) for v in dirs]))
report={'prime':p,'point':point,'source':'X0^3*Y0^3','endpoint_order':['k0','k2','k3'],'source_motion_rhs':rhs,'tangent_direction':[int(v)%p for v in wp],'checks':{'explicit_density_variation':'PASS','cross_gradient_preserves_xi_and_discriminant':'PASS','cross_gradient_divergence_zero':'PASS'},'results':results,'scope':'Tests only the specified motions with a zero third component. A nonzero residual rejects that candidate at this point, not arbitrary three-component currents. No Lean or target certificate.'}
Path(__file__).with_name('source-motion-test.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
