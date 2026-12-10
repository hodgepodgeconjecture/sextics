"""Exact dualizing trace and quadratic obstruction on a split nodal plane conic."""
import sys
from itertools import combinations, permutations
from collections import Counter
import numpy as np
from nodal_source_filter import grad,hes
from monomial_conic_source import modrank

p=13
def reduce_rows(a):
    a=np.asarray(a,dtype=np.int64).copy()%p
    piv=[]
    for j in range(a.shape[1]):
        i=len(piv)
        choices=np.flatnonzero(a[i:,j])
        if not len(choices):continue
        h=i+choices[0]
        a[[h,i]]=a[[i,h]]
        a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
        pivot=a[i].copy()
        a=(a-a[:,j,None]*pivot)%p
        a[i]=pivot
        piv.append(j)
    return a,piv
def kernel(a):
    R,piv=reduce_rows(a)
    free=[j for j in range(a.shape[1]) if j not in piv]
    K=np.zeros((len(free),a.shape[1]),dtype=np.int64)
    K[:,free]=np.eye(len(free),dtype=np.int64)
    K[:,piv]=-R[:len(piv),free].T%p
    return K

class Node:
    def __init__(self,row):
        self.P,self.A,self.B=np.array(row[:18],dtype=np.int64).reshape(3,6)
        plane=np.array([self.P,self.A,self.B])
        piv=reduce_rows(plane)[1]
        self.norms=ns=[i for i in range(6) if i not in piv]
        self.V=V=np.array([(i,1,0) for i in range(10)]+[(i,0,1) for i in range(10)])
        self.x=x=V@plane%p
        self.G=G=np.array([grad(*v) for v in x])%p
        self.trans=trans=np.repeat([self.B,self.A],10,axis=0)
        self.H=H=(G*trans).sum(axis=1)%p
        z,s,t=V.T
        self.qbasis=qb=np.array([z*z,s*s,t*t,z*s,z*t]).T%p
        self.J=J=np.column_stack([(G[:,ns,None]*V[:,None,:]).reshape(-1,9),-H[:,None]*qb])%p
        self.K=K=kernel(J)
        self.source=(x[:,0]**3*x[:,3]**3)%p
        self.image_hit=modrank(np.column_stack((J,self.source)))>14-len(K)
        self.v= np.einsum('ijl,nl->nij',K[:,:9].reshape(-1,3,3),V)%p
        self.dg=qb@K[:,9:].T%p
        self.sections=np.concatenate([self.v,self.dg[:,:,None]],axis=2)
        self.rmap=np.column_stack([G[:,ns],-H])
    def pairing(self,seed=1711):
        rng=np.random.default_rng(seed)
        sec=self.sections
        for trial in range(100):
            ab=np.zeros((20,2,4),dtype=np.int64)
            ab[:,:,:3]=rng.integers(p,size=(2,3))
            ab[:,:,3]=self.V@rng.integers(p,size=(3,2))%p
            vals=np.einsum('nij,nj->ni',ab,self.rmap)%p
            weights=[]
            for branch in (0,1):
                f,g=vals[10*branch:10*branch+10].T
                powers=np.array([[pow(i,k,p) for k in range(5)] for i in range(10)])
                # Leading quintic coefficients at infinity, by fifth differences.
                leading=sum(c*int(v) for c,v in zip((-1,5,-10,10,-5,1),f))*pow(120,-1,p)%p
                if not leading:break
                M=np.column_stack((g[:,None]*powers,f[:,None]*powers))%p
                rhs=np.eye(10,dtype=np.int64)[4]*pow(leading,-1,p)
                U,piv=reduce_rows(np.column_stack((M.T,rhs)))
                if piv!=list(range(10)):break
                weights.extend(U[:,-1]*(1 if branch==0 else -1))
            if len(weights)!=20:continue
            W=np.zeros((20,4,4),dtype=np.int64)
            for a,b,c,d in permutations(range(4)):
                inds=(a,b,c,d)
                sign=(-1)**sum(inds[i]>inds[j] for i,j in combinations(range(4),2))
                W[:,c,d]+=sign*ab[:,0,a]*ab[:,1,b]
            out=np.einsum('n,nik,nkl,njl->ij',self.source*np.array(weights),sec,W,sec)%p
            assert not np.any((out+out.T)%p)
            return out
        raise ArithmeticError('no coprime pivot pair')
    def quadrics(self):
        K,V=self.K,self.V
        ns=self.norms
        z,s,t=V.T
        hs=np.array([hes(*x) for x in self.x])%p
        mixed=np.einsum('nij,nj->ni',hs,self.trans)%p
        Hder=(mixed*self.trans).sum(axis=1)*7%p # 1/2
        vd=K[:,:9].reshape(-1,3,3)
        dvd=np.concatenate([np.tile(vd[:,:,2],(10,1,1)),np.tile(vd[:,:,1],(10,1,1))])
        # Derivative of the five quadratic basis functions across each branch.
        qbder=np.column_stack((z*0,z*0,z*0,t*z,s*z))
        dh=(np.einsum('ni,nki->nk',mixed[:,ns],self.v)+np.einsum('ni,nki->nk',self.G[:,ns],dvd)
            -Hder[:,None]*self.dg-self.H[:,None]*(qbder@K[:,9:].T))%p
        q=np.einsum('nki,nij,nlj->nkl',self.v,hs[:,ns][:,:,ns],self.v)
        cross=self.dg[:,:,None]*dh[:,None,:]
        q=(q-cross-cross.transpose(0,2,1))%p
        # Seven samples on the first line, six on the second determine a sextic on C.
        idx=list(range(7))+list(range(10,16))
        return np.einsum('an,nij->aij',kernel(self.J[idx].T),q[idx])%p

if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()))
        node=Node(row)
        if not node.image_hit:continue
        pairing=node.pairing()
        rk=modrank(pairing)
        hist[len(node.K),rk]+=row[-1]
        if rk:
            assert np.array_equal(node.pairing(592),pairing)
            print(*row,flush=True)
    print(hist,file=sys.stderr)
