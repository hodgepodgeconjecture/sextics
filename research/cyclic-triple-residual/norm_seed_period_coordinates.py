"""Check the two elliptic invariants, their differentials, and the source motion at 11."""
from itertools import permutations
import sympy as sp
from norm_global_bad_locus import C, beta, coords, S, T, X, y, coeffs, record

p=11
z,l=sp.symbols('z l')
u=sp.symbols('u0:3')
b=sp.symbols('b0:4')
line_vars=sp.symbols('p0:6')
variables=line_vars+u
seed=(1,2,0,6,3,9,3,8,7)

def invariants():
    U=sum(v*S**(2-i)*T**i for i,v in enumerate(u))
    B=sum(v*S**(3-i)*T**i for i,v in enumerate(b))
    f=z**3-3*U*z+B
    axes=(S,T,z)
    origin={S:0,T:0,z:1}
    M=sp.hessian(f,axes)
    H=-M.det()/2
    N=sp.hessian(H,axes).subs(origin)
    P=M.subs(origin)
    h=H.subs(origin)
    # Polarize the determinant at (0,0,1); f there equals one.
    q=sp.Poly(0,l)
    for perm in permutations(range(3)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        term=sp.Poly(-sp.Rational(sign,2),l)
        for i,j in enumerate(perm):term*=sp.Poly(P[i,j]+l*N[i,j],l)
        q+=term
    c4=sp.expand(q.nth(1)/3)
    c6=sp.expand((q.nth(2)+3*c4*h)/6)
    assert sp.expand(q.nth(3)-3*c4**2+2*c6*h)==0
    return c4,c6

def residue(x):
    a,b=sp.fraction(sp.cancel(x))
    return int(a)*pow(int(b)%p,-1,p)%p

def main():
    c4,c6=invariants()
    forms=[line_vars[i]*S+line_vars[i+1]*T for i in (0,2,4)]
    sub=dict(zip(coords,[S,*forms,T]))
    norm=sum(v*S**(2-i)*T**i for i,v in enumerate(u))
    # Form the Jacobian by the chain rule before expanding in parameters.
    point=dict(zip(variables,seed))
    at={x:f.subs(point) for x,f in sub.items()}
    g=norm.subs(point)
    equations=coeffs(g**3-C.subs(at,simultaneous=True),6)
    assert all(residue(v)==0 for v in equations)
    directions=[(x,h) for x in coords[1:4] for h in (S,T)]
    J=sp.Matrix.hstack(*[coeffs(-C.diff(x).subs(at,simultaneous=True)*h,6) for x,h in directions],
                       *[coeffs(3*g**2*S**(2-i)*T**i,6) for i in range(3)]).applyfunc(residue)
    J0=J[:,:7]
    assert int(J0.det())%p==9
    A=sp.sympify(record['A'])
    rhs=J[:,7:].row_join(coeffs(A.subs(at,simultaneous=True),6).applyfunc(residue))
    top=(-J0.inv_mod(p)*rhs)%p
    motions=top.col_join(sp.Matrix([[1,0,0],[0,1,0]]))
    bc=coeffs(beta.subs(at,simultaneous=True),3)
    invpoint=dict(zip(u+b,list(seed[6:])+list(bc)))
    dB=sp.Matrix.hstack(*[coeffs(beta.diff(x).subs(at,simultaneous=True)*h,3)
                          for x,h in directions],sp.zeros(4,3))
    chain=sp.zeros(3,6).row_join(sp.eye(3)).col_join(dB)
    jac=sp.Matrix([c4,c6]).jacobian(u+b).subs(invpoint)
    derivatives=(jac*chain*motions).applyfunc(residue)
    a,bv=[residue(f.subs(invpoint)) for f in (c4,c6)]
    # R=c6^2/c4^3 and d=c6/c4, up to a nonzero rational twist constant.
    R,d=residue(sp.Rational(bv*bv,a**3)),residue(sp.Rational(bv,a))
    assert a*bv and R!=1
    change=sp.Matrix([[-3*sp.Rational(R,a),2*sp.Rational(R,bv)],[-sp.Rational(d,a),sp.Rational(1,a)]])
    rd=(change*derivatives).applyfunc(residue)
    print('c4,c6,R,d:',a,bv,R,d)
    print('c4,c6 derivatives [u1,u2,source]:',derivatives.tolist())
    print('R,d derivatives:',rd.tolist(),'minor:',int(rd[:,:2].det())%p)
    assert int(rd[:,:2].det())%p
    correction=(-rd[:,:2].inv_mod(p)*rd[:,2])%p
    print('source lift fixing both:',list(correction))
    assert (rd[:,:2]*correction+rd[:,2])%p==sp.zeros(2,1)

if __name__=='__main__':main()
