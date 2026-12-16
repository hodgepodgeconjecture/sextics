"""Check the full-rank minor supporting the characteristic-zero zero-root exclusion.

See zero-root-exclusion.md for the field and specialization argument.
"""
import json
from pathlib import Path
import numpy as np
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model

root=Path(__file__).resolve().parent
model()
xi,a,b,c,e,f=s.symbols('xi a b c e f')
raw,_,_=build('X1');values=[xi,a,b,c,0,e,f,1,1,2,0]
Q=[s.expand(sum(co*s.prod(v**n for v,n in zip(values,ex)) for co,ex in q)) for q in raw]
assert Q[0]==7*(xi**6+66)
assert 66%3==0 and 66%9!=0  # x^6+66 is Eisenstein at 3.
field=s.QQ.frac_field(xi)
sub={}
for j,var in [(1,a),(2,e),(3,f)]:
    expr=s.expand(Q[j].subs(sub,simultaneous=True))
    coeff=expr.coeff(var)
    assert coeff==(42*xi**5 if j==1 else 5)
    value=s.Poly(-(expr-coeff*var)/coeff,b,c,domain=field).as_expr()
    assert var not in value.free_symbols
    sub[var]=value
    assert s.Poly(Q[j].subs(sub,simultaneous=True),b,c,domain=field).is_zero
polys=[s.Poly(q.subs(sub,simultaneous=True),b,c,domain=field) for q in Q[4:]]
assert [q.total_degree() for q in polys]==[4,5,6]

p=67
record=json.loads((root/'zero-root-certificates-67.json').read_text())
case=next(x for x in record['cases'] if x['xi']==1)
assert case['certificate_degree_bound']==13

def specialize(co):
    num,den=s.fraction(s.cancel(co))
    # Every coefficient has a well-defined reduction at xi=1, p=67.
    assert all(int(v.q)%p for poly in (num,den)
               for v in s.Poly(poly,xi,domain=s.QQ).all_coeffs())
    n=s.Poly(num,xi,domain=s.QQ).eval(1)
    d=s.Poly(den,xi,domain=s.QQ).eval(1)
    assert int(d.p)%p and int(d.q)%p
    v=n/d
    assert int(v.q)%p
    return int(v.p)*pow(int(v.q),-1,p)%p

reduced=[s.Poly.from_dict({ex:specialize(co) for ex,co in q.terms()},(b,c),modulus=p) for q in polys]
assert all(s.Poly(q.as_expr()-s.sympify(saved),b,c,modulus=p).is_zero
           for q,saved in zip(reduced,case['reduced_equations']))
def mons(n):return [(i,d-i) for d in range(n+1) for i in range(d+1)]
columns=mons(13);index={ex:i for i,ex in enumerate(columns)};vectors=[]
for q in reduced:
    for shift in mons(13-q.total_degree()):
        vector=[0]*len(columns)
        for ex,co in q.terms():
            vector[index[tuple(x+y for x,y in zip(ex,shift))]]=int(co)%p
        vectors.append(vector)
matrix=np.array(vectors,dtype=np.int64).T
selected=case['pivot_columns']
assert matrix.shape==(105,136) and len(selected)==105
minor=matrix[:,selected].copy();det=1
for j in range(105):
    rows=np.flatnonzero(minor[j:,j]);assert len(rows)
    k=j+int(rows[0])
    if k!=j:minor[[j,k]]=minor[[k,j]];det=-det
    pivot=int(minor[j,j]);det=det*pivot%p
    minor[j]=minor[j]*pow(pivot,-1,p)%p
    factors=minor[j+1:,j].copy()
    minor[j+1:]=(minor[j+1:]-factors[:,None]*minor[j][None,:])%p
assert det%p
report={'endpoint_minimal_polynomial':'xi^6+66','irreducibility':'Eisenstein at 3',
        'triangular_pivots':['42*xi^5','5','5'],
        'reduced_degrees':[4,5,6],'prime':p,'xi_residue':1,
        'matrix_shape':[105,136],'minor_columns':selected,'minor_determinant_mod_67':int(det%p),
        'checks':{'rational_equation_elimination':'PASS','specialization_matches_modular_certificate':'PASS','full_rank_minor':'PASS'},
        'scope':'Excludes z=d=0 in the characteristic-zero affine incidence fiber K=1,L=2. The accompanying norm/open-set argument extends this exclusion to generic K,L. Not a target certificate.'}
(root/'zero-root-lift.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='minor_columns'},indent=2))
