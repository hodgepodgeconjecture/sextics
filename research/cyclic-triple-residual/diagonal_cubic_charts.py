"""All remaining nontrivial order-three diagonal action charts for twisted cubics at 13."""
from collections import Counter
from itertools import product
import sys
import numpy as np
from equivariant_twisted_cubics import matrix_for_base,rank_by_weight,p,terms

def directions(indices):
    points=np.array(list(product(range(p),repeat=len(indices))),dtype=np.int64)[1:]
    piv=np.argmax(points!=0,axis=1)
    points=points[points[np.arange(len(points)),piv]==1]
    out=np.zeros((len(points),6),dtype=np.int64)
    out[:,indices]=points
    return out

def endpoint(P):
    value=0
    for exps,c in terms:
        term=int(c)
        for a,n in zip(P,exps):
            if n:term=term*pow(int(a),n,p)%p
        value+=term
    return value%p==0

def run(group,origin):
    weights=tuple((v-origin)%3 for v in group)
    inds=[[i for i,j in enumerate(weights) if j==v] for v in range(3)]
    endpoints=np.array([P for P in directions(inds[0]) if endpoint(P)])
    U,V=directions(inds[1]),directions(inds[2])
    hist=Counter()
    if len(endpoints)<2:return hist
    for P in endpoints:
        eligible=np.concatenate([j*endpoints[np.any(endpoints!=P,axis=1)]%p for j in range(1,p)])
        for u,v in product(U,V):
            for e in range(1,p):
                v2=e*v%p
                # Terms depending on t through its cube are evaluated even
                # at z values which have no rational cube root.
                coefficients=[]
                for exp,c in terms:
                    pref=int(c)
                    for i in inds[1]:pref=pref*pow(int(u[i]),exp[i],p)%p
                    for i in inds[2]:pref=pref*pow(int(v2[i]),exp[i],p)%p
                    if not pref:continue
                    shift=sum(j*w for j,w in zip(exp,weights))
                    assert shift%3==0
                    mon=[(i,exp[i]) for i in inds[0] if exp[i]]
                    coefficients.append((pref,shift//3,mon))
                q=eligible
                for z in range(1,6):
                    xx=(P+q*z)%p
                    total=np.zeros(len(q),dtype=np.int64)
                    for pref,shift,mon in coefficients:
                        term=pref*pow(z,shift,p)%p
                        for i,n in mon:term=term*(xx[:,i]**n%p)%p
                        total+=term
                    q=q[total%p==0]
                    if not len(q):break
                for Q in q:
                    base=np.column_stack((P,u,v2,Q))
                    J,A=matrix_for_base(base)
                    rank,hit,blocks=rank_by_weight(J,A,weights)
                    hist[rank,hit,blocks]+=1
                    print(*group,origin,*base.ravel(),rank,int(hit),*blocks)
    return hist

if __name__=='__main__':
    groups=[]
    for tail in product(range(3),repeat=5):
        group=(0,)+tail
        if next((v for v in group if v),0)!=1:continue
        if all(sum(i*j for i,j in zip(group,m))%3==0 for m,c in terms):
            groups.append(group)
    assert len(groups)==4
    for group in groups:
        sizes=Counter(group)
        if len(sizes)!=3:continue
        for origin,size in sizes.items():
            if size>=2:
                hist=run(group,origin)
                print('group',group,'endpoint weight',origin,hist,file=sys.stderr)
