"""Check a balanced blowup at K=0 for the fixed-xi, fixed-Delta repair curve.
Constructs 72 generic branches and their order-nine repair differential jets.
Not an exhaustive classification of all weight regimes or a global primitive.
"""
import json
from pathlib import Path
import sympy as s
from algebraic_curve_model import model
ROOT=Path(__file__).resolve().parent
M=model();aa,bb,cc,hh=M['vars'];xx,kk,ll,zz=M['params']
x,u,b,h,K,L,r,w=s.symbols('x u b h K L rho w');k=s.Rational(5,7)
vs=(x,u,b,h,K);weights=(4,4,1,2,1)
sub={xx:r*L+x,aa:r+u,bb:b,cc:1,hh:h,kk:K,ll:L}
D=[s.rem(s.expand(q.subs(sub,simultaneous=True)),r**6+1,r) for q in M['D']]
def initial(q):
 terms=[(e,c) for e,c in s.Poly(s.expand(q),*vs).terms() if c]
 n=min(sum(a*b for a,b in zip(e,weights)) for e,c in terms)
 return n,s.expand(sum(c*s.prod(a**j for a,j in zip(vs,e)) for e,c in terms if sum(a*b for a,b in zip(e,weights))==n))
initials=[initial(q) for q in D[1:]]
assert all(n==4 for n,q in initials)
E=[q for n,q in initials[3:]]
sol=s.solve(E[1:],[x,u]);R=s.factor(E[0].subs(sol))
assert s.expand(R-(k*k*r*r*h*h-4*k*r*h*(K*K-4*K*L*b+3*L*L*b*b)))==0
T,H,t=s.symbols('T H t');Hexpr=4*(T*T-4*T*L+3*L*L)/(k*r)
X=s.factor((sol[x].subs({K:b*T,h:b*b*H})/b**4).subs(H,Hexpr))
U=s.factor((sol[u].subs({K:b*T,h:b*b*H})/b**4).subs(H,Hexpr))
Y=s.factor(4*X-T*s.diff(X,T))
assert s.cancel(Y-4*(L-T)*(12*L*L-9*L*T+T*T)/(3*r**5))==0
# The order-six raw discriminant from Z0=w/2, Z2=-k*r*h/2,
# Z3=-k*(b^3+b*h)/2. All omitted cubic terms have higher weight.
Z0=w/2;Z2=-k*r*h/2;Z3=-k*(b**3+b*h)/2
raw=-4*Z2**3*Z0-27*Z3**2*Z0**2
raw6=s.factor(raw.subs(h,b*b*H)/b**6)
assert s.cancel(raw6-(k**3*r**3*w*H**3/4-27*k*k*w*w*(1+H)**2/16))==0
# w=2*sigma*rho^3; rho^6=-1. The two signs exhaust w^2=-4.
sigma=s.symbols('sigma');cubic=10*sigma*H**3-189*(H+1)**2
for sign in [-1,1]:
 assert s.cancel(raw6.subs(w,2*sign*r**3)-k*k*(2*sign*r**3)**2*cubic.subs(sigma,sign)/112)==0
# Actual source variation: D -> D+4*s*(K+b*t)^3*Y0(t)^3.
mat=s.Matrix([[s.expand(f.diff(vv).subs({K:b*T,h:b*b*H}))/(b*b if vv==h else 1) for vv in [x,u,h]] for f in E])
force=s.Poly(4*r**3*(T+t)**3*(L+t)**3,t)
source=[s.factor(q.subs(H,Hexpr)) for q in mat.inv()*s.Matrix([-force.nth(j) for j in [4,5,6]])]
Xs,Us,Hs=source
assert s.cancel(Hs+21*r*r*(L-T)/(5*(3*L-T)))==0
assert all(s.cancel(q)==0 for q in mat.subs(H,Hexpr)*s.Matrix(source)+s.Matrix([force.nth(j) for j in [4,5,6]]))
Bs=s.factor((T**3/(6*r*r*L*L)-Xs)/Y)
N=s.factor(s.diff(Y*Hs/s.diff(Hexpr,T)-Y*T*Bs,T)-6*Y*Bs)
expected=-(L-T)**2*(237*L**4-205*L**3*T+14*L*L*T*T+25*L*T**3-5*T**4)/(3*L*L*r*r*(2*L-T)**2*(3*L-T))
assert s.cancel(N-expected)==0
# Genericity over the parameter lambda=L^2/rho. These exact gcds avoid
# assuming a numerical sample represents all parameter values.
y,lam=s.symbols('y lam');Hy=s.Rational(28,5)*lam*(y*y-4*y+3)
forbidden={'nonzero_direction':y,'H_nonzero':(y-1)*(y-3),'simple_T_lift':y-2,
           'endpoint_volume_unit':y*y-9*y+12,
           'nonzero_repair_coefficient':237-205*y+14*y*y+25*y**3-5*y**4}
gcds={}
for sign in [-1,1]:
 P=s.Poly(cubic.subs(sigma,sign),H)
 assert s.gcd(P,P.diff()).degree()==0 and P.eval(0)!=0
 S=s.Poly(cubic.subs({sigma:sign,H:Hy}),y,domain=s.QQ.frac_field(lam))
 assert S.degree()==6 and s.gcd(S,S.diff()).degree()==0
 gcds[str(sign)]={name:s.gcd(S,s.Poly(q,y,domain=s.QQ.frac_field(lam))).degree() for name,q in forbidden.items()}
 assert all(degree==0 for degree in gcds[str(sign)].values())
report={'source':'X0^3*Y0^3','weights':dict(zip(map(str,vs),weights)),
        'blowup':'K=b*T, h=b^2*H, x=b^4*X, u=b^4*U; w=2*sigma*rho^3; sigma=+/-1',
        'initial_D1_to_D6':[str(q) for n,q in initials],'eliminated_incidence_initial':str(R),
        'H':str(Hexpr),'X':str(X),'U':str(U),'Y_4X_minus_T_XT':str(Y),
        'discriminant_selector':str(cubic),'scaled_source_derivatives':dict(zip(['x_s/b^3','u_s/b^3','h_s/b'],map(str,source))),
        'fixed_endpoint_b_source_leading':str(Bs),'repair_coefficient_N':str(N),
        'generic_coprimality_degrees':gcds,'constructed_branch_count':6*2*3*2,
        'orders':{'h':2,'x':4,'generic_Delta':-6,'volume_density':10,'source_Delta_generic':-7,
                  'repair_differential_exact':9,'primitive_first_nonconstant_term':10},
        'repair_differential_leading':'-6*xi^5*N/(rho*w*f_H*H_T) * b^9 db, where f=raw6/H^6',
        'primitive_jet':'g=g0-3*xi^5*N/(5*rho*w*f_H*H_T)*b^10+O(b^11)',
        'checks':{'fixed_target_binding':'PASS','weighted_incidence_equations':'PASS','source_linear_system':'PASS',
                  'simple_branch_roots':'PASS','generic_volume_and_repair_coefficient_units':'PASS','leading_divergence_identity':'PASS'},
        'scope':'Constructs 72 branches in this balanced K=0 chart for generic xi and finite Delta, with exact local jets. Does not exclude other weight regimes, treat w=0, compute the global class, or prove a rational primitive or HasCertificate.'}
(ROOT/'repair-kzero-boundary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['constructed_branch_count','generic_coprimality_degrees','orders','checks','scope']},indent=2))
