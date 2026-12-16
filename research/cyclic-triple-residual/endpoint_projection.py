"""Use the endpoint K as the repair-curve projection coordinate.
This preserves the incidence curve and changes the motion-chart differential
by an exact term. No global exactness result is asserted.
"""
import itertools,json
from pathlib import Path
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model
from line_exactness import inverse,mv
ROOT=Path(__file__).resolve().parent

def construct():
 model()
 xi,delta,K=s.symbols('xi delta K');a,b,c,d,e,f,L,z=s.symbols('a b c d e f L z')
 unknown=(a,b,c,d,e,f,L,z);params=(xi,delta,K)
 raw,derivatives,_=build('X1');old=(xi,a,b,c,d,e,f,K,1,L,z)
 def expr(q):return s.expand(sum(co*s.prod(v**n for v,n in zip(old,ex)) for co,ex in q))
 Q=[expr(q) for q in raw];t=s.Symbol('t');disc=s.discriminant(z+d*t+e*t*t+f*t**3,t)
 F=Q+[disc-delta];J=s.Matrix(F).jacobian(unknown)
 T=s.Matrix([[expr(q) for q in row[:7]] for row in derivatives])
 source=s.Matrix([s.Poly(7*(K+b*t)**3*(xi+a*t)**3,t).nth(j) for j in range(7)])
 grad=s.Matrix([[0,0,0,0,s.diff(disc,d),s.diff(disc,e),s.diff(disc,f)]])
 return {'params':params,'unknown':unknown,'F':F,'J':J,'T':T,'source':source,'grad':grad}

def bind(M):
 old=json.loads((ROOT/'global-exactness-binding.json').read_text());p=old['prime'];pt=old['point']
 q0=json.loads((ROOT/'global-exactness-model.json').read_text())['binding']
 params=[pt[0],q0['parameters']['delta'],pt[7]];values=pt[1:7]+[pt[9],pt[10]]
 sub=dict(zip(M['params'],params))|dict(zip(M['unknown'],values))
 def val(q):
  n,de=s.fraction(s.cancel(q.subs(sub)));return int(n)%p*pow(int(de),-1,p)%p
 assert all(val(q)==0 for q in M['F'])
 J=[[val(q) for q in row] for row in M['J'].tolist()];T=[[val(q) for q in row] for row in M['T'].tolist()]
 dj=int(s.Matrix(J).det())%p;dt=int(s.Matrix(T).det())%p;assert dj and dt
 ji=inverse(J,p);dirs=[mv(ji,[-val(q.diff(v)) for q in M['F']],p) for v in M['params']]
 endpoint=s.Matrix([[0,0,1],[dirs[j][6] for j in range(3)],[dirs[j][7] for j in range(3)]])
 rho=int(endpoint.det())%p;assert rho==-dt*pow(dj,-1,p)%p
 # Coordinate relation between the old beta chart and this K chart.
 betaK=(dirs[2][1]*pt[3]-pt[2]*dirs[2][2])*pow(pt[3]**2,-1,p)%p
 assert rho==old['volume_density']*betaK%p
 source=[val(q) for q in M['source']];v=mv(inverse(T,p),source,p)
 cs=sum(val(q)*v[i] for i,q in enumerate(M['grad']))%p
 assert cs==q0['Delta_source_fixed_endpoints']
 # V_new=V_old+hW; W(K)=1/rho, and V_new(K)=0.
 h=-old['source_motion'][0]*rho%p
 assert (old['source_motion'][0]+h*pow(rho,-1,p))%p==0
 return {'prime':p,'parameters':dict(zip(map(str,M['params']),params)), 'unknown_values':values,
         'J_determinant':dj,'T_determinant':dt,'volume_density':rho,'beta_K':betaK,
         'motion_transition_h':h,'checks':{'curve_equations':'PASS','unit_projection_Jacobian':'PASS',
         'negative_T_over_J_volume':'PASS','beta_to_K_volume_transition':'PASS','actual_source_binding':'PASS','motion_K_component_cancellation':'PASS'},
         'scope':'Exact modular binding for a nonempty projection chart; not a global exactness test.'}

def bounds(M):
 vs=(M['params'][2],)+M['unknown'];NEG=-1000000
 def degree(q):return NEG if q==0 else int(s.Poly(q,*vs).total_degree())
 def detbound(matrix):
  ds=[[degree(q) for q in row] for row in matrix.tolist()];n=len(ds)
  v=max(sum(ds[i][j] for i,j in enumerate(perm)) for perm in itertools.permutations(range(n)))
  return v
 hj=detbound(M['J']);tt=detbound(M['T']);ss=NEG
 for j,q in enumerate(M['grad']):
  if q==0:continue
  A=M['T'].copy();A[:,j]=M['source'];ss=max(ss,degree(q)+detbound(A))
 velocities=[]
 for par in M['params'][:2]:
  rhs=s.Matrix([f.diff(par) for f in M['F']]);bs=[]
  for j in range(8):
   A=M['J'].copy();A[:,j]=rhs;bs.append(detbound(A))
  velocities.append(bs)
 na=tt+3;nc=ss
 N=max(na+2*hj,na-1+max(velocities[0])+hj,nc+2*hj,nc-1+max(velocities[1])+hj)
 return {'J_degree_bound':hj,'T_degree_bound':tt,'S_degree_bound':ss,'source_numerator_degree_bounds':[na,nc],
         'implicit_velocity_numerator_degree_bounds':velocities,'omega_numerator_degree_bound':N,
         'RR_multiple':max(N+1,3*hj),'scope':'Same valuation proof as global-exactness-test.md, for the K-motion chart and its own affine compactification.'}

def main():
 M=construct();bd=bind(M);degs=bounds(M)
 report={'coefficient_field':'Q(xi,delta)','curve_coordinate':'K','unknowns':list(map(str,M['unknown'])),
         'equations':list(map(str,M['F'])), 'source_vector':list(map(str,M['source'])),
         'volume':'rho_K=-det(T)/det(J)',
         'omega_K':'rho_K*K^3/(2*xi^3)-D_xi(rho_K*K^3/(6*xi^2))-D_delta(-S/det(J)), multiplied by dK',
         'exact_transition':'V_K=V_beta+hW with h=-rho_K*V_beta(K); omega_K=omega_beta-dh. Thus g_K=g_beta-h.',
         'binding':bd,'degree_bounds':degs,'global_class_status':'NOT_COMPUTED'}
 (ROOT/'endpoint-projection.json').write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps({'binding':bd,'degree_bounds':degs},indent=2))
if __name__=='__main__':main()
