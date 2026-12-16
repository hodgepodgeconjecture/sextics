"""Bind the global smooth-affine exactness model to the protected source.
Exports polynomial equations and exact differential recipes, with a modular
Jacobian/volume check. Does not evaluate the global de Rham class.
"""
import json
from pathlib import Path
import sympy as s
from algebraic_curve_model import model
from source_root_chart import build
from line_exactness import evaluate,inverse,mv
ROOT=Path(__file__).resolve().parent

def construct():
 model() # protected F,q,A binding
 xi,delta,beta=s.symbols('xi delta beta')
 a,c,d,e,f,K,L,z=s.symbols('a c d e f K L z');unknown=(a,c,d,e,f,K,L,z)
 raw,derivatives,_=build('X1');old=(xi,a,beta*c,c,d,e,f,K,1,L,z)
 def expr(q):return s.expand(sum(co*s.prod(v**n for v,n in zip(old,ex)) for co,ex in q))
 Q=[expr(q) for q in raw];t=s.Symbol('t')
 disc=s.discriminant(z+d*t+e*t*t+f*t**3,t)
 F=Q+[disc-delta]
 J=s.Matrix(F).jacobian(unknown)
 T=s.Matrix([[expr(q) for q in row[:7]] for row in derivatives])
 source=[s.Poly(7*(K+beta*c*t)**3*(xi+a*t)**3,t).nth(j) for j in range(7)]
 grad=s.Matrix([[0,0,0,0,s.diff(disc,d),s.diff(disc,e),s.diff(disc,f)]])
 return {'params':(xi,delta,beta),'unknown':unknown,'F':F,'J':J,'T':T,
         'source':s.Matrix(source),'disc_grad':grad,'raw':raw,'derivatives':derivatives,'old':old}

def finite_binding(M):
 data=json.loads((ROOT/'finite-curve-algebra.json').read_text())['fibers'][0];p=data['prime']
 def evpoly(co,t):
  value=0
  for a in reversed(co):value=(value*t+int(a))%p
  return value
 co=data['discriminant_minimal_polynomial_coefficients_ascending']
 roots=[v for v in range(p) if evpoly(co,v)==0];assert len(roots)==1
 delt=roots[0];slopes=[evpoly(data['slope_polynomials_in_discriminant'][j],delt) for j in ['a','b','c']]
 assert delt and slopes[2]
 endpoint=data['endpoint'];xi0=endpoint['xi'];K0=endpoint['k0'];L0=endpoint['k2'];z0=endpoint['k3']
 base=model();aa,bb,cc,hh=base['vars'];xx,kk,ll,zz=base['params'];sub={aa:slopes[0],bb:slopes[1],cc:slopes[2],hh:1,xx:xi0,kk:K0,ll:L0,zz:z0}
 def mod(q):
  n,de=s.fraction(s.cancel(q));return int(n)%p*pow(int(de),-1,p)%p
 D=[mod(q.subs(sub)) for q in base['D']];B=[mod(q.subs(sub)) for q in base['B']]
 kap=5*pow(7,-1,p)%p;w=(2*z0+kap*K0**3)%p
 w1=D[1]*pow(2*w,-1,p)%p
 w2=(D[2]-w1*w1)*pow(2*w,-1,p)%p
 w3=(D[3]-2*w1*w2)*pow(2*w,-1,p)%p
 Z=[(v-kap*b)*pow(2,-1,p)%p for v,b in zip([w,w1,w2,w3],B)]
 point=[xi0]+slopes+Z[1:]+[K0,1,L0,z0]
 assert all(evaluate(q,point,p)%p==0 for q in M['raw'])
 beta0=slopes[1]*pow(slopes[2],-1,p)%p
 params=dict(zip(M['params'],[xi0,delt,beta0]));values=[slopes[0],slopes[2]]+Z[1:]+[K0,L0,z0]
 subs=params|dict(zip(M['unknown'],values))
 def mat(A):return [[mod(q.subs(subs)) for q in row] for row in A.tolist()]
 assert all(mod(q.subs(subs))==0 for q in M['F'])
 J=mat(M['J']);T=mat(M['T']);detJ=int(s.Matrix(J).det())%p;detT=int(s.Matrix(T).det())%p
 assert detJ and detT
 ji=inverse(J,p);ti=inverse(T,p)
 # Derivatives of the endpoint coordinates in (xi,delta,beta).
 directions=[]
 for param in M['params']:
  forcing=[-mod(q.diff(param).subs(subs))%p for q in M['F']]
  directions.append(mv(ji,forcing,p))
 endpoint_jac=s.Matrix([[direction[j] for direction in directions] for j in [5,6,7]])
 volume=int(endpoint_jac.det())%p
 assert volume==slopes[2]*detT*pow(detJ,-1,p)%p
 source=[mod(q.subs(subs)) for q in M['source']]
 source_direction=mv(ti,source,p)
 assert source_direction[0]==K0**3*pow(6*xi0**2,-1,p)%p
 grad=[mod(q.subs(subs)) for q in M['disc_grad']]
 delta_source=sum(a*b for a,b in zip(grad,source_direction))%p
 S=sum(a*b for a,b in zip(grad,mv([[detT*v%p for v in row] for row in ti],source,p)))%p
 assert volume*delta_source%p==slopes[2]*S*pow(detJ,-1,p)%p
 return {'prime':p,'original_point':point,'parameters':dict(zip(['xi','delta','beta'],[xi0,delt,beta0])),
         'unknown_values':values,'T_determinant':detT,'J_determinant':detJ,
         'volume_density':volume,'Delta_source_fixed_endpoints':delta_source,
         'checks':{'all_eight_curve_equations':'PASS','smooth_nonempty_projection_chart':'PASS',
                   'volume_density_cT_over_J':'PASS','actual_source_xi_velocity':'PASS',
                   'source_determinant_cancellation':'PASS'},
         'scope':'One exact modular point verifies nonempty unit conditions and the implemented coordinate binding. It is not an exactness test.'}

def main():
 M=construct();binding=finite_binding(M)
 out={'coefficient_field':'Q(xi,delta); beta is the curve coordinate',
      'parameters':list(map(str,M['params'])),'unknowns':list(map(str,M['unknown'])),
      'equations':list(map(str,M['F'])),'jacobian_J':[[str(q) for q in row] for row in M['J'].tolist()],
      'original_incidence_jacobian_T':[[str(q) for q in row] for row in M['T'].tolist()],
      'actual_source_vector':list(map(str,M['source'])),'discriminant_dependent_gradient':list(map(str,M['disc_grad'])),
      'ring':'A=Q(xi,delta)[beta,a,c,d,e,f,K,L,z,1/(c*det(J)*det(T))]/(F_0,...,F_7)',
      'derivations':'D_p=partial_p-(J^(-1)*F_p) dot partial_unknown for p=xi,delta,beta',
      'S':'discriminant_dependent_gradient * adjugate(T) * actual_source_vector',
      'volume_density':'rho=c*det(T)/det(J)',
      'omega_coefficient':'rho*K^3/(2*xi^3)-D_xi(rho*K^3/(6*xi^2))-D_delta(c*S/det(J))',
      'complete_criterion':'omega is exact in the incidence function field iff its class vanishes in H^1_dR(A/Q(xi,delta))=A/D_beta(A). The latter is a vector-space quotient, not an ideal quotient.',
      'primitive_ring_lemma':'In characteristic zero, a pole of a rational g of order m>0 gives a pole of dg of order m+1. Thus a primitive of a regular differential on this smooth affine curve is regular on the curve.',
      'global_class_status':'NOT_COMPUTED','binding':binding,
      'limits':['Prior generic incidence irreducibility identifies the localized component.',
                'No complete de Rham reduction or finite basis of H1 is supplied.',
                'No negative exactness conclusion from bounded searches, modular computations, or solver timeouts.',
                'No rational primitive, Lean certificate, or protected-target solve.']}
 (ROOT/'global-exactness-model.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'binding':binding,'global_class_status':out['global_class_status']},indent=2))
if __name__=='__main__':main()
