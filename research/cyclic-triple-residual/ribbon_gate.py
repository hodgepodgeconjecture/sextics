"""Normal obstruction, dualizing trace and primary quadrics on plane double lines."""
from collections import Counter
from itertools import permutations,combinations
import sys
import numpy as np
import sympy as sp
from pointed_source import protected
from nodal_source_filter import grad,hes
from nodal_dualizing import reduce_rows,kernel,modrank

p=13
inverse_vand=np.array(sp.Matrix([[pow(i,j,p) for j in range(7)] for i in range(7)]).inv_mod(p)).astype(np.int64)
def interpolate(values):
    return np.einsum('ab,b...->a...',inverse_vand,values)%p
def product2(x,y):return np.array([x[0]*y[0],x[0]*y[1]+x[1]*y[0]])%p
def determinant_coeff(ab):
    W=np.zeros((2,10,4,4),dtype=int)
    for i,j,k,l in permutations(range(4)):
        v=(i,j,k,l)
        sign=(-1)**sum(v[a]>v[b] for a,b in combinations(range(4),2))
        W[:,: ,k,l]+=sign*product2(ab[:,:,0,i],ab[:,:,1,j])
    return W%p
class Ribbon:
    def __init__(self,row):
        P,R,I=np.array(row[:18]).reshape(3,6)
        z=np.arange(10);one=z*0+1;zero=z*0
        self.ns=ns=[j for j in range(6) if j not in reduce_rows([P,R,I])[1]]
        self.x=x=(z[None,:,None]*P+R+np.arange(7)[:,None,None]*I)%p
        def sample(fun):
            return np.array([[fun(*v) for v in xs] for xs in x])%p
        f=interpolate(sample(protected))
        assert not f[:2].any()
        self.H=H=f[2:]
        self.G=G=interpolate(sample(grad))[:,:,ns]
        self.V=V=np.array([np.column_stack((z,one,zero)),np.column_stack((zero,zero,one))])
        self.qb=q=np.array([np.column_stack((z*z,one,z,zero,zero)),np.column_stack((zero,zero,zero,z,one))])%p
        J=np.concatenate((product2(G[:2,:,:,None],V[:,:,None,:]).reshape(2,10,9),
                          -product2(H[:2,:,None],q)),axis=2)%p
        self.J=J.reshape(20,14);self.K=K=kernel(self.J)
        self.source=interpolate(x[:,:,0]**3*x[:,:,3]**3)[:2]
        self.hit=modrank(np.column_stack((self.J,self.source.ravel())))>14-len(K)
        self.map=np.concatenate((G[:2],-H[:2,:,None]),axis=2)%p
        self.v=np.einsum('bnl,kil->bnki',V,K[:,:9].reshape(-1,3,3))%p
        self.dg=np.einsum('bnj,kj->bnk',q,K[:,9:])%p
        self.secs=np.concatenate((self.v,self.dg[:,:,:,None]),axis=3)
    def pairing(self,seed=1711):
        rng=np.random.default_rng(seed)
        powers=np.array([[pow(i,k,p) for k in range(5)] for i in range(10)])
        for _ in range(400):
            ab=np.zeros((2,10,2,4),dtype=int)
            ab[0,:,:,:3]=rng.integers(p,size=(2,3))
            ab[:,:,:,3]=self.V@rng.integers(p,size=(3,2))%p
            vals=product2(ab,self.map[:,:,None,:]).sum(axis=3)%p
            f,g=vals[:,: ,0],vals[:,:,1]
            lead=f[:,:6]@(np.array([-1,5,-10,10,-5,1])*pow(120,-1,p))%p
            if not lead[0]:continue
            M=np.concatenate((g[:,:,None]*powers,f[:,:,None]*powers),axis=2).transpose(0,2,1)%p
            r0=np.eye(10,dtype=int)[4]*pow(int(lead[0]),-1,p)%p
            A,piv=reduce_rows(np.column_stack((M[0],np.eye(10,dtype=int))))
            if piv!=list(range(10)):continue
            w0=A[:,10:]@r0%p
            w1=A[:,10:]@(-r0*int(lead[1])*pow(int(lead[0]),-1,p)-M[1]@w0)%p
            scalar=product2(np.stack((w0,w1)),self.source)
            W=determinant_coeff(ab);sec=self.secs
            factors=[scalar,sec,W,sec]
            value=sum(np.einsum('n,nik,nkl,njl->ij',*[f[int(i==j)] for i,f in enumerate(factors)]) for j in range(4))%p
            assert not ((value+value.T)%p).any()
            return value
        raise ArithmeticError('no coprime trace pivots')
    def quadrics(self):
        H,G,v,dg=self.H,self.G,self.v,self.dg
        dh=[]
        for k in (2,3):
            a=sum(np.einsum('ni,nji->nj',G[k-i],v[i]) for i in (0,1))
            a-=sum(H[k-i,:,None]*dg[i] for i in (0,1))
            dh.append(a%p)
        hs=interpolate([[hes(*x) for x in xs] for xs in self.x])[:2,:,self.ns][:,:,:,self.ns]
        Q=[]
        for k in (0,1):
            h=sum(np.einsum('nki,nij,nlj->nkl',v[i],hs[j],v[k-i-j]) for i in range(k+1) for j in range(k+1-i))
            c=sum(dg[i,:,:,None]*dh[k-i][:,None,:] for i in range(k+1))
            Q.append((h-c-c.transpose(0,2,1))%p)
        return np.einsum('an,nij->aij',kernel(self.J.T),np.concatenate(Q))%p
if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()));C=Ribbon(row)
        rk=-1
        if C.hit:
            P=C.pairing();rk=modrank(P)
            if rk:
                assert np.array_equal(P,C.pairing(592))
                Q=C.quadrics();print(*row,'|',len(P),rk,modrank(Q.reshape(len(Q),-1)))
        hist[len(C.K),C.hit,rk]+=row[-1]
    print(hist,file=sys.stderr)
