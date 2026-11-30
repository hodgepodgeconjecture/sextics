"""Compute a conservative global Riemann-Roch bound for any primitive.
The proof is in global-exactness-test.md. Does not compute the RR basis.
"""
import itertools,json
from pathlib import Path
import sympy as s
from global_exactness_model import construct
M=construct();xi,delta,beta=M['params'];polynomial_vars=(beta,)+M['unknown']
NEG=-1000000
def degree(q):return NEG if q==0 else int(s.Poly(q,*polynomial_vars).total_degree())
def det_bound(matrix):
 ds=[[degree(q) for q in row] for row in matrix.tolist()];n=len(ds)
 value=max(sum(ds[i][j] for i,j in enumerate(perm)) for perm in itertools.permutations(range(n)))
 assert value>=0
 return value
h=det_bound(M['J']);td=det_bound(M['T'])
sd=NEG
for j,q in enumerate(M['disc_grad']):
 if q==0:continue
 C=M['T'].copy();C[:,j]=M['source']
 sd=max(sd,degree(q)+det_bound(C))
def velocity_bounds(param):
 rhs=s.Matrix([f.diff(param) for f in M['F']]);out=[]
 for j in range(8):
  C=M['J'].copy();C[:,j]=rhs
  out.append(det_bound(C))
 return out
px=velocity_bounds(xi);pd=velocity_bounds(delta)
na=td+4;nc=sd+1
# omega=P/H^3 d beta. Differentiating a rational numerator through the
# implicit system introduces at most one extra H; the quotient rule one more.
N=max(na+2*h,na-1+max(px)+h,nc+2*h,nc-1+max(pd)+h)
rr=max(N+1,3*h)
report={'polynomial_variables':list(map(str,polynomial_vars)),
        'base_field_parameters':['xi','delta'],
        'det_J_degree_upper_bound':h,'det_T_degree_upper_bound':td,'S_degree_upper_bound':sd,
        'xi_velocity_numerator_degree_bounds':px,'delta_velocity_numerator_degree_bounds':pd,
        'rho_a_numerator_degree_upper_bound':na,'rho_Delta_source_numerator_degree_upper_bound':nc,
        'omega_representation':'omega=P/H^3 d beta; H=det(J)',
        'P_degree_upper_bound':N,'primitive_bound':f'H^3*g belongs to L({rr}*D_infinity)',
        'RR_multiple':rr,
        'D_infinity':'Pullback of the hyperplane at infinity to the normalization of the projective closure of the selected affine curve component.',
        'complete_linear_equation':'For p in the stated Riemann-Roch space, solve H*D_beta(p)-3*p*D_beta(H)=P*H in the function field; then g=p/H^3.',
        'proof_dependencies':['Characteristic zero pole differentiation.',
          'Each affine coordinate has pole divisor bounded by D_infinity.',
          'The determinant and implicit-derivative degree bounds recorded here.',
          'Prior selected-component identification and nonempty Jacobian chart.'],
        'status':'BOUND_PROVED_BASIS_AND_CLASS_NOT_COMPUTED',
        'limits':['The bound is conservative; it is not a claim about the dimension or practical size of the RR space.',
          'No characteristic-zero normalization, RR basis, or complete linear solve has been performed.',
          'A failed smaller ansatz or modular projection probe cannot answer this complete test.']}
Path(__file__).with_name('global-pole-bound.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
