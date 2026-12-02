"""Explicit modular certificates excluding a double root at t=0, K=1,L=2.

The characteristic-zero lift of one full-rank case is checked separately.
"""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model
from finite_curve_algebra import rref

parser=argparse.ArgumentParser()
parser.add_argument('--prime',type=int,default=13)
parser.add_argument('--output',default=str(Path(__file__).with_name('zero-root-certificates.json')))
args=parser.parse_args()
model()
p=args.prime
assert s.isprime(p) and p not in [2,3,5,7,11]
xi,a,b,c,e,f=s.symbols('xi a b c e f')
vs=(xi,a,b,c,e,f)
raw,_,_=build('X1')
vals=[xi,a,b,c,0,e,f,1,1,2,0]
Q=[s.Poly(sum(co*s.prod(v**n for v,n in zip(vals,ex)) for co,ex in q),*vs,modulus=p).as_expr() for q in raw]
roots=[r for r in range(p) if int(Q[0].subs(xi,r))%p==0]
assert len(roots)==6
assert s.Poly(Q[0]-7*s.prod(xi-r for r in roots),xi,modulus=p).is_zero

def monomials(degree):
    return [(j,d-j) for d in range(degree+1) for j in range(d+1)]

cases=[]
for r in roots:
    sub={xi:r}
    for index,var in [(1,a),(2,e),(3,f)]:
        others=tuple(v for v in (a,b,c,e,f) if v not in sub)
        q=s.Poly(Q[index].subs(sub,simultaneous=True),*others,modulus=p).as_expr()
        coeff=s.expand(q).coeff(var)
        assert coeff.is_Integer and int(coeff)%p
        rest=s.expand(q-coeff*var)
        assert var not in rest.free_symbols
        sub[var]=s.Poly(-pow(int(coeff)%p,-1,p)*rest,b,c,modulus=p).as_expr()
        assert s.Poly(Q[index].subs(sub,simultaneous=True),b,c,modulus=p).is_zero
    polys=[s.Poly(q.subs(sub,simultaneous=True),b,c,modulus=p) for q in Q[4:]]
    for degree in range(8,17):
        mons=monomials(degree); mi={m:i for i,m in enumerate(mons)}
        rows=[]; labels=[]
        for j,q in enumerate(polys):
            for shift in monomials(degree-q.total_degree()):
                row=[0]*len(mons)
                for ex,co in q.terms():
                    row[mi[tuple(x+y for x,y in zip(ex,shift))]]=int(co)%p
                rows.append(row);labels.append((j,shift))
        matrix=np.array(rows,dtype=np.int64).T
        target=np.zeros(len(mons),dtype=np.int64);target[mi[(0,0)]]=1
        reduced,piv=rref(np.column_stack([matrix,target]),p)
        if matrix.shape[1] in piv:
            continue
        coeffs=np.zeros(matrix.shape[1],dtype=np.int64)
        for i,col in enumerate(piv):coeffs[col]=reduced[i,-1]
        assert np.array_equal(matrix@coeffs%p,target)
        multipliers=[s.Integer(0)]*3
        for value,(j,shift) in zip(coeffs,labels):
            multipliers[j]+=int(value)*b**shift[0]*c**shift[1]
        assert s.Poly(sum(m*q.as_expr() for m,q in zip(multipliers,polys))-1,b,c,modulus=p).is_zero
        cases.append({'xi':r,'substitutions':{str(v):str(sub[v]) for v in (a,e,f)},
                      'reduced_equations':[str(q.as_expr()) for q in polys],
                      'certificate_degree_bound':degree,
                      'matrix_shape':list(matrix.shape),'matrix_rank':len(piv),
                      'pivot_columns':piv,
                      'multipliers':[str(s.Poly(m,b,c,modulus=p).as_expr()) for m in multipliers],
                      'identity':f'sum(multiplier_i * reduced_equation_i) = 1 mod {p}'})
        break
    else:
        raise AssertionError(f'No certificate within tested bounds at xi={r}')
    print(f'xi={r}: explicit degree-{degree} unit-ideal identity verified',flush=True)
report={'prime':p,'parameters':[1,2],'stratum':'z=d=0',
        'method':'Split the squarefree endpoint polynomial, eliminate a,e,f by unit linear equations, verify explicit two-variable unit-ideal identities.',
        'cases':cases,'status':'PASS',
        'scope':f'No geometric solutions over the algebraic closure of F{p} in this affine stratum. A characteristic-zero conclusion requires a separate rank-lifting argument.'}
Path(args.output).write_text(json.dumps(report,indent=2)+'\n')
