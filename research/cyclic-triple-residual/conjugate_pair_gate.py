"""Protected pairing and quadratic deformation equations on conjugate line pairs."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, combinations, product
import sys

import numpy as np
from paired_plane_audit import F, coords, sp
from pointed_source import orbit
from nodal_dualizing import reduce_rows, kernel, modrank

p=13
def pack(a,b):return a%p+p*(b%p)
a,b=np.indices((p*p,p*p))
add=pack(a%p+b%p,a//p+b//p)
mul=pack((a%p)*(b%p)+2*(a//p)*(b//p),(a%p)*(b//p)+(a//p)*(b%p))
idx=np.arange(169)
neg=pack(-idx,-(idx//p))
inv=np.zeros(169,dtype=int)
for i in range(1,169):inv[i]=np.flatnonzero(mul[i]==1)[0]
power=np.ones((7,169),dtype=int)
for k in range(1,7):power[k]=mul[power[k-1],idx]
def stack(a):return np.concatenate((a%13,a//13))
def extension_sum(subscripts,*args):
    # Multilinearity over the prime field, with u^2=2.
    real=imag=0
    for parts in product((0,1),repeat=len(args)):
        v=np.einsum(subscripts,*[a//p if j else a%p for a,j in zip(args,parts)])
        k=sum(parts)
        if k%2:imag+=2**(k//2)*v
        else:real+=2**(k//2)*v
    return pack(real,imag)
@lru_cache(None)
def terms(ds):
    return sp.Poly(sp.diff(F,*[coords[i] for i in ds]) if ds else F,*coords).terms()
def evaluate(x,ds=()):
    v=np.zeros(len(x),dtype=int)
    for exps,c in terms(ds):
        term=int(c)%13
        for i,j in enumerate(exps):
            if j:term=mul[term,power[j,x[:,i]]]
        v=add[v,term]
    return v

class Pair:
    def __init__(self,row):
        self.P,self.R,self.I=np.array(row).reshape(3,6)
        plane=np.stack((self.P,self.R,self.I))
        piv=reduce_rows(plane)[1]
        assert len(piv)==3
        self.ns=ns=[i for i in range(6) if i not in piv]
        z=np.arange(10);one=np.ones(10,dtype=int);u=p*one
        self.V=V=np.column_stack((z,one,u))
        self.x=x=pack(z[:,None]*self.P+self.R,self.I)
        assert not any(evaluate(x))
        G=np.column_stack([evaluate(x,(i,)) for i in range(6)])
        self.G=G[:,ns]
        self.H=H=mul[inv[mul[2,p]],extension_sum('ni,i->n',G,self.I)]
        self.qb=qb=np.column_stack((z*z%p,one,z,z*p,u))
        self.J=J=np.column_stack((mul[self.G[:,:,None],V[:,None,:]].reshape(10,9),mul[neg[H[:,None]],qb]))
        self.K=K=kernel(stack(J))
        self.v=extension_sum('ijl,nl->nij',K[:,:9].reshape(-1,3,3),V)
        self.dg=extension_sum('ni,ki->nk',qb,K[:,9:])
        self.sections=np.concatenate((self.v,self.dg[:,:,None]),axis=2)
        self.map=np.column_stack((self.G,neg[H]))
        self.source=mul[power[3,x[:,0]],power[3,x[:,3]]]
        self.hit=modrank(stack(np.column_stack((J,self.source))))>14-len(K)
    def pairing(self,seed=1711):
        rng=np.random.default_rng(seed)
        powers=np.array([[pow(i,k,p) for k in range(5)] for i in range(10)])
        for _ in range(300):
            ab=np.zeros((10,2,4),dtype=int)
            ab[:,:,:3]=rng.integers(p,size=(2,3))
            ab[:,:,3]=extension_sum('nk,kj->nj',self.V,rng.integers(p,size=(3,2)))
            f,g=extension_sum('nij,nj->ni',ab,self.map).T
            leading=extension_sum('i,i->',f[:6],np.array([-1,5,-10,10,-5,1])*pow(120,-1,p)%p)
            if not leading:continue
            M=mul[np.column_stack((g[:,None]*np.ones((1,5),int),f[:,None]*np.ones((1,5),int))),np.tile(powers,(1,2))].T
            # Solve M w = rhs over the quadratic field, using prime-field coordinates.
            block=np.block([[M%p,2*(M//p)],[M//p,M%p]])
            rhs=np.eye(10,dtype=int)[4]*int(inv[leading]%13)
            rhs=np.r_[rhs,np.eye(10,dtype=int)[4]*int(inv[leading]//13)]
            U,piv=reduce_rows(np.column_stack((block,rhs)))
            if piv!=list(range(20)):continue
            weights=pack(U[:10,-1],U[10:,-1])
            W=np.zeros((10,4,4),dtype=int)
            for a,b,c,d in permutations(range(4)):
                ids=(a,b,c,d)
                term=mul[ab[:,0,a],ab[:,1,b]]
                if sum(ids[i]>ids[j] for i,j in combinations(range(4),2))%2:term=neg[term]
                W[:,c,d]=add[W[:,c,d],term]
            value=extension_sum('n,nik,nkl,njl->ij',mul[self.source,weights],self.sections,W,self.sections)
            # Tr(value/(2u)) is the coefficient of u.
            out=value//13
            assert not np.any((out+out.T)%p)
            return out
        raise ArithmeticError('no coprime section pivots')
    def quadrics(self):
        ns=self.ns
        hs=np.stack([np.column_stack([evaluate(self.x,(i,j)) for j in range(6)]) for i in range(6)],axis=1)
        cross=extension_sum('nij,j->ni',hs,self.I)
        Ht=mul[inv[mul[4,p]],add[extension_sum('ni,i->n',cross,self.I),neg[mul[2,self.H]]]]
        z=self.V[:,0];zero=z*0;one=zero+1
        qbt=np.column_stack((zero,zero,zero,z,one))
        vt=self.K[:,:9].reshape(-1,3,3)[:,:,2]
        dH=add[extension_sum('ni,nki->nk',cross[:,ns],self.v),extension_sum('ni,ki->nk',self.G,vt)]
        dH=add[dH,neg[mul[Ht[:,None],self.dg]]]
        dH=add[dH,neg[mul[self.H[:,None],qbt@self.K[:,9:].T%p]]]
        dH=mul[dH,inv[mul[2,p]]]
        bil=extension_sum('nki,nij,nlj->nkl',self.v,hs[:,ns][:,:,ns],self.v)
        prod=mul[self.dg[:,:,None],dH[:,None,:]]
        bil=add[bil,neg[add[prod,prod.transpose(0,2,1)]]]
        # Redundant evaluations are harmless: identically zero relations are removed by ranks.
        return np.einsum('an,nij->aij',kernel(stack(self.J).T),stack(bil))%p
if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()))
        C=Pair(row)
        rk=r=-1
        if C.hit:
            P=C.pairing();rk=modrank(P)
            if rk:
                assert np.array_equal(P,C.pairing(592))
                R=kernel(P);Q=C.quadrics()
                mixed=np.einsum('ri,aij->arj',R,Q).reshape(len(Q),-1)%p
                forms=np.einsum('ha,aij->hij',kernel(mixed.T),Q)
                r=modrank(forms.reshape(len(forms),len(P)**2)%p)
                print(*row,'|',len(P),rk,r)
        hist[len(C.K),C.hit,rk,r]+=len(orbit(row[:6]))
    print(hist,file=sys.stderr)
