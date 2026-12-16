"""Exact source certificates at the Fermat fiber and their moving-support linearization."""
from itertools import combinations
import sympy as sp
from norm_global_bad_locus import F,X,x,w,y,a,b,k,record

axes=(X,x,w,y,a,b)
A=sp.sympify(record['A'])
F0=sum(t**6 for t in axes)
mixed=sp.Poly(sp.expand((F-F0)/k),*axes).monoms()
assert len(mixed)==6
def mon(ex):
    return sp.prod(t**n for t,n in zip(axes,ex))

def divergence(N):
    return sum(v.diff(t) for t,v in zip(axes,N))

def differential(F,N):
    return sum(F.diff(t)*v for t,v in zip(axes,N))

def homogeneous_lifts(label,degree):
    missing=degree-sum(label)
    if missing<0:return []
    if missing==0:return [mon(label)]
    assert missing==6
    return [mon(label)*t**6 for t in axes]

def coefficients(*polys):
    out={}
    for block,f in enumerate(polys):
        for exponent,c in sp.Poly(f,*axes).terms():
            if c:out[block,exponent]=c
    return out

def check(subset,ex):
    D=sum(axes[i]**6 for i in subset)
    N=[A*t/6 if i in subset else sp.Integer(0) for i,t in enumerate(axes)]
    div=divergence(N)
    assert sp.expand(differential(F0,N)-A*D)==0
    assert sp.expand(D*div-differential(D,N))==0
    M=mon(ex)
    # Delta D has the character of M. This degree-six character is one-dimensional.
    Aexp=(3,0,0,3,0,0)
    cols=[coefficients(-A*M,M*div-differential(M,N))]
    for i,t in enumerate(axes):
        label=tuple((ai+ei+(j==i))%6 for j,(ai,ei) in enumerate(zip(Aexp,ex)))
        for n in homogeneous_lifts(label,7):
            cols.append(coefficients(6*t**5*n,D*n.diff(t)-D.diff(t)*n))
    quotient_label=tuple((ai+ei)%6 for ai,ei in zip(Aexp,ex))
    for q in homogeneous_lifts(quotient_label,6):
        cols.append(coefficients(0,-F0*q))
    rhs=coefficients(-differential(M,N),0)
    keys=sorted(set().union(rhs,*cols))
    mat=sp.Matrix([[c.get(key,0) for c in cols] for key in keys])
    aug=mat.row_join(sp.Matrix([rhs.get(key,0) for key in keys]))
    return mat.rank(),aug.rank()

if __name__=='__main__':
    for ex in mixed:print('monomial',ex)
    for i in (0,3):
        for j,h in combinations((1,2,4,5),2):
            I=(i,j,h)
            results=[check(I,ex) for ex in mixed]
            assert any(aug>rank for rank,aug in results)
            print(I,results)
