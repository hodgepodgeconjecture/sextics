"""Verify a simple discriminant zero on one of 120 finite incidence sheets.
This is an exact modular witness for the local lifting argument in the note,
not a current or HasCertificate proof.
"""
import json,runpy,sys,tempfile
from pathlib import Path
import numpy as np
import sympy as s
from algebraic_curve_model import monomials,rank_witness
from source_root_chart import build
from line_exactness import evaluate,inverse,mv,compile_poly
ROOT=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix='single-sheet-') as directory:
 old_argv=sys.argv
 try:
  sys.argv=['sheet_discriminant_audit.py','--xi','24','--L','21','--z','31','--output',str(Path(directory)/'fiber.json')]
  data=runpy.run_path(str(ROOT/'sheet_discriminant_audit.py'),run_name='__main__')
 finally:sys.argv=old_argv
 report=json.loads((Path(directory)/'fiber.json').read_text())
p=data['p'];md=data['md'];mats=data['mat'];op=data['op'];rref=data['rref']
assert report['discriminant_rank']==119 and report['trace_pairing_rank']==120
rr,piv=rref(md,p);free=next(j for j in range(120) if j not in piv)
v=np.zeros(120,dtype=np.int64);v[free]=1;v[piv]=-rr[:119,free]%p
assert not np.any(md@v%p)
j=int(np.flatnonzero(v)[0]);inv=pow(int(v[j]),-1,p)
def eigenvalue(matrix):
 value=int((matrix@v%p)[j])*inv%p
 assert np.array_equal(matrix@v%p,value*v%p)
 return value
slopes=[eigenvalue(m) for m in mats];Z=[eigenvalue(op(q)) for q in data['Z']]
assert Z[0]==31
point=[24]+slopes+Z[1:]+[1,1,21,31]
Q,D,_=build('X1');x=s.symbols('xi a b c d e f k0 k1 k2 k3');t=s.Symbol('t')
ev=lambda q:evaluate(q,point,p)%p
assert all(ev(q)==0 for q in Q)
jac=[[ev(q) for q in row] for row in D];dep=[row[:7] for row in jac]
determinant=int(s.Matrix(dep).det())%p;assert determinant
mi=inverse(dep,p)
delta=s.discriminant(x[10]+x[4]*t+x[5]*t*t+x[6]*t**3,t)
assert ev(compile_poly(delta,x))==0
grad=[ev(compile_poly(s.diff(delta,v),x)) for v in x]
endpoint_derivatives=[]
for k in [7,9,10]:
 direction=mv(mi,[-row[k] for row in jac],p)+[int(j==k) for j in range(7,11)]
 endpoint_derivatives.append(sum(a*b for a,b in zip(grad,direction))%p)
assert endpoint_derivatives[2]!=0
# The eight equations Q_0,...,Q_6,Delta have a nonsingular square
# Jacobian in (xi,a,b,c,d,e,f,z), keeping K=1,L=21,k1=1 fixed.
augmented=[row[:7]+[row[10]] for row in jac]+[grad[:7]+[grad[10]]]
aug_det=int(s.Matrix(augmented).det())%p
assert aug_det==determinant*endpoint_derivatives[2]%p and aug_det
# Certify no points at infinity for the degree-(4,5,6) complete intersection.
# Taking the degree-d top part of the affine equations sets h=0.
cols=monomials(13);index={e:j for j,e in enumerate(cols)};rows=[];labels=[]
for k,(f,d) in enumerate(zip(data['fs'],[4,5,6])):
 for mult in monomials(13-d):
  row=[0]*len(cols)
  for e,co in f.terms():
   if sum(e)==d:row[index[tuple(a+b for a,b in zip(e,mult))]]=int(co)%p
  rows.append(row);labels.append([k,list(mult)])
rank,chosen=rank_witness(rows,p);assert rank==105
selected=np.array([rows[j] for j in chosen],dtype=np.int64)
# Determinant by modular elimination, independent of rank_witness row selection.
a=selected.copy();det=1
for i in range(105):
 j=next(j for j in range(i,105) if a[j,i]%p)
 if j!=i:a[[i,j]]=a[[j,i]];det=-det
 pivot=int(a[i,i]);det=det*pivot%p
 for j in range(i+1,105):a[j]=(a[j]-int(a[j,i])*pow(pivot,-1,p)*a[i])%p
assert det
# Check the actual source and the local Kummer pairing at this good fiber.
source=s.Poly(7*(x[7]+x[2]*t)**3*(x[0]+x[1]*t)**3,t)
source_direction=mv(mi,[ev(compile_poly(source.nth(j),x)) for j in range(7)],p)+[0]*4
source_delta=sum(a*b for a,b in zip(grad,source_direction))%p
assert source_direction[0]==point[7]**3*pow(6*point[0]**2,-1,p)%p
w=(2*point[10]+5*pow(7,-1,p)*point[7]**3)%p
z_xi=-6*point[0]**5*pow(w,-1,p)%p
delta_xi=endpoint_derivatives[2]*z_xi%p
assert delta_xi
fixed_xi_delta=(source_delta-source_direction[0]*delta_xi)%p
local_pairing=-2*fixed_xi_delta*pow(w*w*delta_xi*delta_xi,-1,p)%p
# Three Newton doublings give a directly replayable lift modulo 67^8.
polynomials=Q+[compile_poly(delta,x)]
variables=list(range(7))+[10]
jacobian=D+[[compile_poly(s.diff(delta,v),x) for v in x]]
lift=point[:]
for precision in [2,4,8]:
 modulus=p**precision
 matrix=[[evaluate(row[j],lift,modulus) for j in variables] for row in jacobian]
 correction=mv(inverse(matrix,modulus),[evaluate(q,lift,modulus) for q in polynomials],modulus)
 for j,corr in zip(variables,correction):lift[j]=(lift[j]-corr)%modulus
 assert all(evaluate(q,lift,modulus)%modulus==0 for q in polynomials)
out={'prime':p,'point_order':[str(v) for v in x],'point':point,
     'fiber':report,'incidence_jacobian_determinant':determinant,
     'discriminant_endpoint_derivatives':dict(zip(['k0','k2','k3'],endpoint_derivatives)),
     'Q_and_discriminant_augmented_determinant':aug_det,
     'local_pairing_diagnostic':{'w':w,'delta_xi':delta_xi,'delta_source_fixed_endpoints':source_delta,'delta_source_fixed_xi':fixed_xi_delta,'one_local_contribution':local_pairing,'scope':'One simple-zero contribution only, not the global pairing.'},
     'hensel_lift':{'prime':p,'precision':8,'point':lift,'fixed_K_L':[1,21],'eight_equations_vanish':'PASS'},
     'infinity_certificate':{'degree':13,'matrix_shape':[len(rows),len(cols)],'rank':rank,
          'selected_original_rows':[labels[j] for j in chosen],'selected_determinant':int(det)},
     'checks':{'unique_discriminant_zero_sheet':'PASS','original_incidence_equations':'PASS',
               'simple_zero_in_k3_direction':'PASS','nonsingular_augmented_lift':'PASS',
               'no_slope_chart_points_at_infinity':'PASS'},
     'scope':'Modular certificate supporting the stated characteristic-zero local lifting argument. Component identification uses the separate incidence-irreducibility argument. Does not rule out non-scalar correspondences, compute the global pairing, construct a rational current, or prove HasCertificate.'}
(ROOT/'single-sheet-zero.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['fiber','infinity_certificate']},indent=2))
