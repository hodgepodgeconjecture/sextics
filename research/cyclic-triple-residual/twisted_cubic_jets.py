"""Full second-order test at the six rank-17 equivariant twisted cubics."""
from collections import Counter
from itertools import combinations_with_replacement
import sys

import numpy as np
from equivariant_twisted_cubics import normal_matrix, p, terms, sp
from nodal_dualizing import kernel, reduce_rows

def obstruction(P,Q,e):
    base,J,source=normal_matrix(P,Q,e)
    gl2=np.zeros((4,6,4),dtype=np.int64)
    for j in range(4):
        gl2[0,:,j]=(3-j)*base[:,j]
        gl2[1,:,j]=j*base[:,j]
        if j<3:gl2[2,:,j+1]=(3-j)*base[:,j]
        if j:gl2[3,:,j-1]=j*base[:,j]
    gl2=gl2.reshape(4,24)
    assert not np.any((J@gl2.T)%p)
    piv=reduce_rows(gl2)[1]
    assert len(piv)==4
    free=[i for i in range(24) if i not in piv]
    R=J[:,free]
    K=kernel(R)
    assert len(K)==3
    lifts=np.zeros((3,24),dtype=np.int64)
    lifts[:,free]=K
    lifts=lifts.reshape(3,6,4)
    obstruction_rows=kernel(R.T)
    assert len(obstruction_rows)==2

    # Pull back the six-variable Hessian to the parametrized cubic. Each
    # quartic derivative restricts to a binary form of degree twelve.
    powers=[[np.ones(1,dtype=np.int64)] for _ in base]
    for v,row in zip(base,powers):
        for _ in range(4):row.append(np.convolve(row[-1],v)%p)
    H=np.zeros((6,6,13),dtype=np.int64)
    for exps,c in terms:
        for i,j in combinations_with_replacement(range(6),2):
            factor=exps[i]*(exps[j]-(j==i))
            if not factor:continue
            value=np.ones(1,dtype=np.int64)
            for k,n in enumerate(exps):
                value=np.convolve(value,powers[k][n-(k==i)-(k==j)])%p
            H[i,j]+=int(c)*factor*value
            if i!=j:H[j,i]+=int(c)*factor*value
    z=sp.symbols('v0:3')
    forms=[0,0]
    for a,b in combinations_with_replacement(range(3),2):
        value=np.zeros(19,dtype=np.int64)
        for i in range(6):
            for j in range(6):
                value+=np.convolve(np.convolve(lifts[a,i],lifts[b,j]),H[i,j]%p)
        coeff=obstruction_rows@value%p
        for i,c in enumerate(coeff):
            forms[i]+=int(c)*(1 if a==b else 2)*z[a]*z[b]
    polys=[sp.Poly(f,*z,modulus=p) for f in forms]
    gcd=sp.gcd(*polys)
    return [f.as_expr() for f in polys],gcd.total_degree()

if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        *v,rank,hit,r0,r1,r2=map(int,line.split())
        if rank==19:continue
        assert (rank,hit,r0,r1,r2)==(17,0,7,5,5)
        forms,degree=obstruction(v[:4],v[4:8],v[8])
        print(v,forms,degree)
        hist[degree]+=1
    assert hist=={0:6}
    print('quadratic gcd degrees:',hist)
