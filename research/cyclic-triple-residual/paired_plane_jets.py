"""Detect nonidentity of the single residual incidence equation in the full map space."""
from paired_plane_lifts import coeffs, terms, weights
from paired_plane_audit import p, rank, DomainMatrix, sp, Counter, sys
import numpy as np
Powers=np.array([[pow(i,n,p) for n in range(13)] for i in range(p)],dtype=np.int64)
interpolate=np.array(sp.Matrix(Powers).inv_mod(p)).astype(np.int64)
def jets(row,limit=10):
    d,e,h=row[6:9]
    j=-pow(row[-1],-1,p)%p
    scale=[1,1,d,j,h*j,e]
    col=[(i,k) for i in range(6) for k in range(3)]
    grads=[coeffs(scale,(i,)) for i in range(6)]
    J=sp.Matrix([[grads[i][n-k] if n>=k else 0 for i,k in col] for n in range(13)])
    dm=DomainMatrix.from_Matrix(J).convert_to(sp.GF(p))
    piv=list(dm.rref()[1])
    K=np.array(dm.nullspace().to_Matrix()).astype(np.int64)
    idx=[i for i in range(13) if i!=9]
    solve=np.array(J.extract(idx,piv).inv_mod(p)).astype(np.int64)
    const=np.array([v*Powers[:,w] for v,w in zip(scale,weights)])%p
    # GL(2) changes the binary frame (its center also scales all six quadratics).
    orbit=[]
    for source,target in ((1,1),(1,0),(0,1),(0,0)):
        tangent=np.zeros((6,3),dtype=np.int64)
        for i,w in enumerate(weights):
            mult=w if source else 2-w
            if mult: tangent[i,w-source+target]=scale[i]*mult
        orbit.append(tangent.ravel()%p)
    assert rank(orbit)==4
    basis=list(orbit)
    for k in K:
        if rank(basis+[k])>len(basis):basis.append(k)
    assert len(basis)==6
    v,w=basis[-2:]
    # More directions than the degree of any tested binary leading form.
    directions=[v+i*w for i in range(limit+1)]+[w]
    found=[]
    for direction in directions:
        co=np.zeros((6,limit+1,p),dtype=np.int64)
        co[:,0]=const
        co[:,1]=direction.reshape(6,3)@Powers[:,:3].T%p
        for order in range(2,limit+1):
            out=np.zeros(p,dtype=np.int64)
            for mult,c in terms:
                series=np.zeros((order+1,p),dtype=np.int64)
                series[0]=1
                for i,power in enumerate(mult):
                    for _ in range(power):
                        acc=np.zeros_like(series)
                        for l in range(order+1):
                            acc[l:]+=series[:order+1-l]*co[i,l]
                        series=acc%p
                out+=int(c)*series[-1]
            res=interpolate@out%p
            if res[9]:
                found.append((order,int(res[9])))
                break
            delta=np.zeros(18,dtype=np.int64)
            delta[piv]=-solve@res[idx]%p
            co[:,order]=delta.reshape(6,3)@Powers[:,:3].T%p
    return min(found) if found else None
if __name__=='__main__':
    summary=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()))
        if row[:6]==[0,2,1,5,3,4]:
            ans=jets(row)
            print(row[6:9],ans,flush=True)
            summary[ans and ans[0]]+=1
    print(summary)
