"""Compare the descended trace and quadrics with the characteristic-zero formulas at 13."""
from conjugate_pair_gate import Pair,modrank,reduce_rows
from paired_plane_audit import sp
import numpy as np
import sys

def verify(row):
    C=Pair(row)
    P,R,I=C.P,C.R,C.I
    assert C.ns==[2,3,4] and list(P[[0,1,2,4,5]])==[0,1,0,0,0]
    d,r,e=map(int,(R[2],P[3],I[5]))
    assert list(R)==[1,0,d,0,0,0] and list(I)==[0,0,0,0,0,e]
    lam=2*e*e%13
    assert (d**3+1)%13==(r**6+1)%13==(lam**3-8)%13==0
    # Retain the original b=Y2 coordinate; the sampled t in Pair is b/e.
    basis=C.K[:,[0,1,2,6,7,8]].copy()
    basis[:,[2,5]]=basis[:,[2,5]]*pow(e,-1,13)%13
    inv=reduce_rows(np.column_stack((basis,np.eye(6,dtype=int))))[0][:,6:]
    assert np.array_equal(inv@basis%13,np.eye(6))
    W,w,v,E,a,b=xs=sp.symbols('W w v E a b')
    mu=-10*pow(3*lam**2*d*d,-1,13)
    polys=[3*W*E,3*(W*a+E*w)+lam*W*E,3*(W*b+E*v)+mu*E**2,
           3*(w*b+v*a)+pow(r,-1,13)*W*E+lam*(W*b+E*v)+2*mu*E*a]
    expected=np.array([sp.hessian(f,xs).tolist() for f in polys],dtype=np.int64).reshape(4,36)%13
    found=(inv@C.quadrics()@inv.T).reshape(-1,36)%13
    assert modrank(found)==modrank(expected)==modrank(np.vstack((found,expected)))==4
    pi=inv@C.pairing()@inv.T%13
    model=np.zeros((6,6),dtype=int)
    model[0,5]=model[2,3]=1
    model-=model.T.copy()
    assert pi[0,5] and np.array_equal(pi,pi[0,5]*model%13)
if __name__=='__main__':
    count=0
    for line in sys.stdin:
        data,ranks=line.split('|')
        if int(ranks.split()[1])==4:
            verify(list(map(int,data.split())))
            count+=1
    assert count==27
    print('PASS: all 27 representative-point records with rank-four pairing')
