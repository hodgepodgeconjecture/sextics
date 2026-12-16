"""Screen split nodal conics at point-orbit representatives where the source is nonzero."""
from itertools import product, combinations
from collections import Counter
import numpy as np
import sys
from pointed_source import protected,coords,sp,F,grad
from monomial_conic_source import modrank
dirs=np.array([(0,)*i+(1,)+tail for i in range(5) for tail in product(range(13),repeat=4-i)],dtype=np.int64)
def lines(P):
    pivot=next(i for i,v in enumerate(P) if v)
    V=np.insert(dirs,pivot,0,axis=1)
    for t in range(6):
        v=(V+t*np.array(P))%13
        V=V[protected(*v.T)%13==0]
    # P at infinity gives seventh zero.
    return V

hes=sp.lambdify(coords,sp.hessian(F,coords),modules='numpy',cse=True)
def nodal(P,A,B):
    plane=np.array([P,A,B],dtype=np.int64)
    for piv in combinations(range(6),3):
        if modrank(plane[:,piv])==3:break
    norms=sorted(set(range(6))-set(piv))
    rows=[]
    for z,s,t in [(1,0,0)]+[(i,1,0) for i in range(13)]+[(i,0,1) for i in range(13)]:
        x=np.array([z,s,t])@plane%13
        G=np.array(grad(*x))%13
        # F|plane = st H. On the node recover H by its mixed derivative.
        if s: H=G@B
        elif t: H=G@A
        else: H=A@(hes(*x)%13)@B
        rows.append([G[n]*v for n in norms for v in (z,s,t)]+[H*v for v in (z*z,s*s,t*t,z*s,z*t)]+[x[0]**3*x[3]**3])
    J=np.array(rows,dtype=np.int64)[:,:14]
    r=modrank(J)
    in_D=all(plane[:,4]==0)
    if in_D:
        pos=3*norms.index(4)
        fixed=modrank(np.vstack([J,np.eye(14,dtype=np.int64)[pos:pos+3]]))==r
    else:fixed=False
    return in_D,fixed,14-r,modrank(np.array(rows,dtype=np.int64))>r,modrank(np.vstack([J,[0]*9+[1,0,0,0,0]]))>r
if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        P=list(map(int,line.split()))
        if P[0]*P[3]==0:continue
        for A,B in combinations(lines(P),2):
            key=nodal(P,A,B);hist[key]+=1
            if key[3] and not key[1]:print('unresolved:',P,A,B,key)
    print(hist)
