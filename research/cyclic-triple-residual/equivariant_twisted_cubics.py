"""Enumerate the complete indicated mu_3-equivariant twisted-cubic chart at 13."""
from collections import Counter
from itertools import product
import sys

import numpy as np
from monomial_conic_source import modrank
from paired_plane_audit import F,coords,sp

p = 13
k = 10
def surface(v):
    x,w,y,a = v.T
    return (x**6+w**6+y**6+a**6+k*x*w**3*y*a)%p

def polynomial(z, P, Q, e):
    V=(P+z*Q)%p
    x,w,y,a=V.T
    return (surface(V)+z*z+pow(int(e),6,p)*z**4+
            k*z*(x*y*a+w**3+e*x*a**3+e*w**3*a)+k*e**2*z*z*y*a)%p

terms = sp.Poly(F,*coords).terms()
def normal_matrix(P,Q,e):
    base=np.zeros((6,4),dtype=np.int64)
    base[0,1]=1
    base[5,2]=e
    base[1:5,0]=P
    base[1:5,3]=Q
    J,source=matrix_for_base(base)
    return base,J,source

def matrix_for_base(base):
    powers=[[np.ones(1,dtype=np.int64)] for _ in base]
    for v,row in zip(base,powers):
        for _ in range(6):row.append(np.convolve(row[-1],v)%p)
    dF=np.zeros((6,16),dtype=np.int64)
    f=np.zeros(19,dtype=np.int64)
    def monomial(exps):
        out=np.ones(1,dtype=np.int64)
        for row,n in zip(powers,exps):
            if n:out=np.convolve(out,row[n])%p
        return out
    for exps,c in terms:
        f+=int(c)*monomial(exps)
        for i,n in enumerate(exps):
            if n:
                dx=list(exps)
                dx[i]-=1
                dF[i]+=int(c)*n*monomial(dx)
    assert not np.any(f%p)
    J=np.zeros((19,24),dtype=np.int64)
    for i in range(6):
        for j in range(4):J[j:j+16,i*4+j]=dF[i]
    source=monomial((3,0,0,3,0,0))
    return J%p,source%p

def differential(P,Q,e):
    base,J,source=normal_matrix(P,Q,e)
    return rank_by_weight(J,source,(1,0,0,0,0,2))

def rank_by_weight(J,source,weights):
    rank=modrank(J)
    by_weight=[]
    for weight in range(3):
        columns=[4*i+j for i,w in enumerate(weights) for j in range(4) if (j-w)%3==weight]
        rows=list(range(weight,19,3))
        by_weight.append(modrank(J[np.ix_(rows,columns)]))
    assert sum(by_weight)==rank and not np.any(np.delete(source,np.arange(0,19,3))%p)
    return rank,modrank(np.column_stack((J,source)))>rank,tuple(by_weight)

if __name__ == '__main__':
    points=np.array(list(product(range(p),repeat=4)),dtype=np.int64)[1:]
    points=points[surface(points)==0]
    piv=np.argmax(points!=0,axis=1)
    normalized=points*(np.array([pow(int(v),-1,p) for v in points[np.arange(len(piv)),piv]]))[:,None]%p
    reps=np.unique(normalized,axis=0)
    counts=Counter()
    for P in reps:
        eligible=points[np.any(normalized!=P,axis=1)]
        for e in range(1,p):
            Q=eligible
            # Constant and top coefficients vanish. Five more roots suffice.
            for z in range(1,6):
                Q=Q[polynomial(z,P,Q,e)==0]
                if not len(Q):break
            for q in Q:
                rank,hit,blocks=differential(P,q,e)
                counts[rank,hit,blocks]+=1
                print(*P,*q,e,rank,int(hit),*blocks)
    print('endpoint points',len(reps),'curves',sum(counts.values()),'rank and source obstruction',counts,file=sys.stderr)
