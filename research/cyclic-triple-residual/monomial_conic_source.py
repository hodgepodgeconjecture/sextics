"""Check the protected column on the geometric monomial family, including nonsplit parameters."""
import numpy as np
from paired_plane_audit import F,coords,p,sp
from collections import Counter
from itertools import product
d=sp.Symbol('d')
k=10
weights=(1,2,1,0,0,2)
terms=sp.Poly(F,*coords).terms()

def modrank(a):
    a=a.copy()%p
    i=0
    for j in range(a.shape[1]):
        choices=np.flatnonzero(a[i:,j])
        if not len(choices):continue
        h=i+choices[0]
        a[[i,h]]=a[[h,i]]
        a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
        a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i])%p
        i+=1
    return i

def check(e,h):
    z=d**3
    f=sp.Poly(1+z*z+k*z+k*((1+z)**2*pow(h**3,-1,p)-z*(1+z)*pow(h,-1,p)),d,modulus=p)
    assert f.degree()==6 and f.nth(0)!=0
    assert sp.gcd(f,sp.Poly(d**3+1,d,modulus=p)).degree()==0
    f=f.monic()
    companion=np.zeros((6,6),dtype=np.int64)
    companion[1:,:-1]=np.eye(5,dtype=np.int64)
    companion[:,-1]=[-int(f.nth(i))%p for i in range(6)]
    I=np.eye(6,dtype=np.int64)
    y=-(I+companion@companion@companion)*pow(e*h*h,-1,p)%p
    scale=[I,I,companion,y,h*y%p,e*I%p]
    powers=[[I] for _ in scale]
    for v,ls in zip(scale,powers):
        for _ in range(6):ls.append(ls[-1]@v%p)
    normals=np.zeros((13,18,6,6),dtype=np.int64)
    restricted=np.zeros((13,6,6),dtype=np.int64)
    for exps,c in terms:
        degree=sum(w*i for w,i in zip(weights,exps))
        prod=I
        for i,n in enumerate(exps):prod=prod@powers[i][n]%p
        restricted[degree]+=int(c)*prod
        for j,n in enumerate(exps):
            if not n:continue
            prod=I
            for i,m in enumerate(exps):prod=prod@powers[i][m-int(i==j)]%p
            for shift in range(3):normals[degree-weights[j]+shift,3*j+shift]+=int(c)*n*prod
    assert not np.any(restricted%p) and not np.any(normals[9]%p)
    J=normals.transpose(0,2,1,3).reshape(78,108)
    return modrank(J),sp.gcd(f,f.diff()).degree()
if __name__=='__main__':
    roots=[h for h in range(p) if pow(h,6,p)==p-1]
    result=Counter(check(e,h) for e,h in product(roots,repeat=2))
    assert result=={(72,0):36}
    print(result)
