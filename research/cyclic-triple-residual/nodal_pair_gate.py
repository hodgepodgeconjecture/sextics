"""Test simultaneous second-order extension on every tangent plane with nonzero trace."""
from nodal_dualizing import *
import sympy as sp

def projected_obstruction(n):
    P=n.pairing()
    R=kernel(P)
    Q=n.quadrics()
    assert P.shape==(4,4) and len(R)==2
    # Find a quadratic relation that is constant along the radical of the pairing.
    mixed=np.einsum('ri,aij->arj',R,Q).reshape(len(Q),-1)%p
    comb=kernel(mixed.T)
    binary=np.einsum('ha,aij->hij',comb,Q).reshape(len(comb),16)%p
    return modrank(binary)
def graph(n):
    P=n.pairing()
    R=kernel(P)
    i,j=next((i,j) for i,j in combinations(range(4),2) if P[i,j])
    v,w=sp.Matrix.eye(4)[:,i],sp.Matrix.eye(4)[:,j]
    a,b,c,d=sp.symbols('a b c d')
    v+=sp.Matrix(R.T)*sp.Matrix([a,b]);w+=sp.Matrix(R.T)*sp.Matrix([c,d])
    eq=[(u.T*sp.Matrix(Q)*y)[0] for Q in n.quadrics() for u,y in ((v,v),(v,w),(w,w))]
    return sp.groebner(eq,a,b,c,d,modulus=p)
if __name__=='__main__':
    hist=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()));n=Node(row)
        r=projected_obstruction(n)
        hist[r]+=row[-1]
        if not r:print(row,graph(n),flush=True)
    print(hist)
