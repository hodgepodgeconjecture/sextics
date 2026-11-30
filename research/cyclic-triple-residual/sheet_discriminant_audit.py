"""Inspect discriminant multiplication on a specified modular endpoint fiber.
No characteristic-zero monodromy or global-current conclusion is automatic.
"""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from algebraic_curve_model import model
from finite_curve_algebra import quotient,inverse,rref
parser=argparse.ArgumentParser();parser.add_argument('--prime',type=int,default=67);parser.add_argument('--xi',type=int,default=1);parser.add_argument('--L',type=int,default=2);parser.add_argument('--z',type=int,default=0);parser.add_argument('--output',default=str(Path(__file__).with_name('sheet-discriminant-audit.json')));args=parser.parse_args()
p=args.prime;assert s.isprime(p) and p not in [2,3,7]
M=model();a,b,c,h=M['vars'];xi,K,L,z=M['params']
sub={xi:args.xi,K:1,L:args.L,z:args.z,h:1};vs=(a,b,c);kap=5*pow(7,-1,p)%p;w=(2*args.z+kap)%p
assert (args.xi**6+2+args.L**6+args.z**2+kap*args.z)%p==0 and w

def poly(e):
 q=s.Poly(e,*vs)
 return s.Poly.from_dict({ex:int(co.p)*pow(int(co.q),-1,p)%p for ex,co in q.terms()},vs,modulus=p)
ds=[poly(q.subs(sub)) for q in M['D']];bs=[poly(q.subs(sub)) for q in M['B']]
n2=4*w*w*ds[2]-ds[1]**2;n3=8*w**4*ds[3]-4*w*w*ds[1]*ds[2]+ds[1]**3
fs=[64*w**6*ds[4]-4*ds[1]*n3-n2**2,64*w**8*ds[5]-n2*n3,256*w**10*ds[6]-n3**2]
C,I,F,N,rank=quotient(fs,12,p)
C1,I1,F1,N1,rank1=quotient(fs,13,p)
basis=[C[j] for j in F];change=N1[:,[I1[e] for e in basis]]
change_rank=len(rref(change,p)[1])
if change_rank!=120:
 report={'prime':p,'endpoint':{'xi':args.xi,'K':1,'L':args.L,'z':args.z},'degree_12_and_13_free_dimensions':[len(F),len(F1)],'transition_rank':change_rank,'status':'REJECTED_FIBER_PRESENTATION','scope':'The truncated bases do not give the required 120-dimensional algebra. No discriminant or sheet conclusion follows.'}
 Path(args.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));raise SystemExit(0)
ci=inverse(change,p)
mat=[]
for j in range(3):
 shifted=[tuple(v+int(k==j) for k,v in enumerate(e)) for e in basis]
 mat.append(ci@N1[:,[I1[e] for e in shifted]]%p)
unit=ci@N1[:,I1[(0,0,0)]]%p;eye=np.eye(120,dtype=np.int64)
assert all(np.array_equal(x@y%p,y@x%p) for x in mat for y in mat)
cache={(0,0,0):eye}
def mon(e):
 if e not in cache:
  j=next(j for j,v in enumerate(e) if v);prev=list(e);prev[j]-=1
  cache[e]=mat[j]@mon(tuple(prev))%p
 return cache[e]
def op(q):
 out=np.zeros((120,120),dtype=np.int64)
 for e,co in q.terms():out=(out+int(co)*mon(e))%p
 return out
assert all(not np.any(op(q)) for q in fs)
for j,e in enumerate(basis):assert np.array_equal(mon(e)@unit%p,eye[:,j])
Z=[poly(args.z),(ds[1]*pow(2*w,-1,p)-kap*bs[1])*pow(2,-1,p),(n2*pow(8*w**3,-1,p)-kap*bs[2])*pow(2,-1,p),(n3*pow(16*w**5,-1,p)-kap*bs[3])*pow(2,-1,p)]
z0,z1,z2,z3=Z
D=z2*z2*z1*z1-4*z3*z1**3-4*z2**3*z0-27*z3*z3*z0*z0+18*z3*z2*z1*z0
md=op(D);rd=len(rref(md,p)[1]);rd2=len(rref(md@md%p,p)[1])
print('Discriminant ranks:',rd,rd2,flush=True)
# Nondegeneracy of the trace pairing certifies reducedness of this finite algebra.
bm=[mon(e) for e in basis]
gram=np.array([m.reshape(-1) for m in bm])@np.array([m.T.reshape(-1) for m in bm]).T%p
trace_rank=len(rref(gram,p)[1])
report={'prime':p,'endpoint':{'xi':args.xi,'K':1,'L':args.L,'z':args.z},'dimension':120,'macaulay_ranks':[rank,rank1],'discriminant_rank':rd,'discriminant_squared_rank':rd2,'trace_pairing_rank':trace_rank,'checks':{'commuting_multiplication_matrices':'PASS','original_reduced_equations':'PASS','basis_cyclicity':'PASS'},'scope':'Exact finite endpoint-fiber algebra only. No global good reduction, characteristic-zero sheet identification, or current claimed.'}
Path(args.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
