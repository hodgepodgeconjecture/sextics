"""Exclude all degree-six certificate denominators for the pinned target.

Use the two normalized ordinary equations. Only a necessary consequence
of the second equation in the Jacobian ring is needed. All character
blocks are used; the denominator need not have any symmetry.
"""
from itertools import combinations_with_replacement,product
import numpy as np
import sympy as sp
from norm_global_bad_locus import F,X,x,w,y,a,b,record

P=101
axes=(X,x,w,y,a,b)
source=sp.Poly(sp.sympify(record['A']),*axes).monoms()[0]
polynomial={m:int(c) for m,c in sp.Poly(7*F,*axes).terms()}
units=[tuple(int(i==j) for j in range(6)) for i in range(6)]
weights=list(product(range(3),range(3),range(2)))

def monomials(degree,n=6):
    if n==1:
        yield (degree,)
    else:
        for i in range(degree+1):
            for tail in monomials(degree-i,n-1):yield (i,)+tail

def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def weight(m):return (m[2]%3,(m[0]+2*m[5])%3,sum(m[3:])%2)
def add_weight(a,b):return tuple((i+j)%k for i,j,k in zip(a,b,(3,3,2)))
def derivative(f,i):
    return {sub(m,units[i]):v*m[i] for m,v in f.items() if m[i]}
def shifted(f,m,scale=1):return {add(n,m):v*scale for n,v in f.items()}
gradient=[derivative(polynomial,i) for i in range(6)]

def basis_matrix(columns):
    keys=sorted(set().union(*columns))
    return np.array([[col.get(m,0) for col in columns] for m in keys],dtype=np.int64)

def echelon(matrix,reduced=False,prime=P):
    M=np.asarray(matrix,dtype=np.int64).copy()%prime
    pivots=[]
    for j in range(M.shape[1]):
        r=len(pivots)
        candidates=np.flatnonzero(M[r:,j])
        if not len(candidates):continue
        i=r+candidates[0]
        M[[r,i]]=M[[i,r]]
        row=M[r]*pow(int(M[r,j]),-1,prime)%prime
        tail=M if reduced else M[r+1:]
        tail[:]=(tail-tail[:,j:j+1]*row)%prime
        M[r]=row
        pivots.append(j)
    return M,pivots

def jacobian_columns(degree,h):
    return [shifted(gradient[i],m) for m in monomials(degree-5) for i in range(6)
            if weight(sub(m,units[i]))==h]

def multiplication_rank(degree,prime=P):
    rank=0
    jac_rank=0
    for h in weights:
        cols=jacobian_columns(degree+6,h)
        split=len(cols)
        cols.extend({add(m,source):1} for m in monomials(degree) if weight(add(m,source))==h)
        _,pivots=echelon(basis_matrix(cols),prime=prime)
        rank+=sum(j>=split for j in pivots)
        jac_rank+=sum(j<split for j in pivots)
    # The six partials have Koszul Hilbert series over Q by smoothness.
    expected=sum(sum(m)==degree+6 for m in product(range(5),repeat=6))
    assert jac_rank==len(list(monomials(degree+6)))-expected
    return rank

def curvature_quadrics(fields):
    weights_L=[weight(sub(units[j],units[i])) for i,j in fields]
    hessian=[[derivative(f,j) for j in range(6)] for f in gradient]
    quadrics=[]
    for h in weights:
        cols=jacobian_columns(6,h)
        split=len(cols)
        pairs=[(i,j) for i,j in combinations_with_replacement(range(len(fields)),2)
               if add_weight(weights_L[i],weights_L[j])==h]
        for i,j in pairs:
            a,b=fields[i];c,d=fields[j]
            cols.append(shifted(hessian[a][c],add(units[b],units[d]),1 if i==j else 2))
        R,pivots=echelon(basis_matrix(cols),True)
        # The 36 linear multiples of the six partials are independent in
        # this degree. Thus these quotient equations lift over Z_(101).
        assert pivots[:split]==list(range(split))
        for row in R[split:len(pivots),split:]:
            quadrics.append((h,{pair:int(v) for pair,v in zip(pairs,row) if v}))
    return weights_L,quadrics

def kill_off_diagonal(weights_L,quadrics):
    n=len(weights_L)
    killed=set()
    for h in ((0,0,0),(0,0,1)):
        triples=[t for t in combinations_with_replacement(range(n),3)
                 if add_weight(weights_L[t[0]],add_weight(weights_L[t[1]],weights_L[t[2]]))==h]
        index={t:j for j,t in enumerate(triples)}
        rows=[]
        for w,q in quadrics:
            for i in range(n):
                if add_weight(w,weights_L[i])!=h:continue
                row=np.zeros(len(triples),dtype=np.int64)
                for pair,v in q.items():row[index[tuple(sorted((*pair,i)))]]=v
                rows.append(row)
        R,pivots=echelon(rows,True)
        for i,j in enumerate(pivots):
            a,b,c=triples[j]
            if a==b==c and np.count_nonzero(R[i])==1:killed.add(a)
    return killed

def main():
    assert multiplication_rank(6)==426
    fields=[(i,j) for i in range(6) for j in reversed(range(6)) if (i,j)!=(5,5)]
    W,quadrics=curvature_quadrics(fields)
    killed=kill_off_diagonal(W,quadrics)
    assert killed=={n for n,(i,j) in enumerate(fields) if i!=j}
    diagonal={i:z for i,z in zip(sorted(set(range(len(W)))-killed),sp.symbols('z:5'))}
    equations=[sum(c*diagonal[i]*diagonal[j] for (i,j),c in q.items() if i in diagonal and j in diagonal)
               for _,q in quadrics]
    G=sp.groebner(equations,*diagonal.values(),modulus=P,order='grevlex')
    assert G.is_zero_dimensional
    powers=[f.LM(order=G.order).exponents for f in G.polys
            if sum(e!=0 for e in f.LM(order=G.order).exponents)==1]
    print('Multiplication rank 426; curvature quadrics',len(quadrics),
          '; off-diagonal cubes in ideal',len(killed))
    print('Pure leading powers on the five remaining parameters:',powers)

if __name__=='__main__':main()
