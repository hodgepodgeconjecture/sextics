"""Symbolic quadratic residual at the rank-four trace seeds (characteristic zero)."""
import sympy as sp
from paired_plane_audit import F,coords

s,z,t,d,r,lam,k=sp.symbols('s z t d r lam k',nonzero=True)
W,E=sp.symbols('W E')
# Keep k abstract in the seven mixed terms of the protected polynomial.
diagonal=sum(x**6 for x in coords)
poly=diagonal+k*(F/7-diagonal)*sp.Rational(7,5)
P={x:v for x,v in zip(coords,(s,z,d*s,r*z,0,t))}
q=t*t-lam*s*s
H=t**4+lam*s*s*t*t+lam**2*s**4
def reduce(expr):
    n,den=sp.cancel(expr.subs(k,lam**3+2)).as_numer_denom()
    for var,eq in ((r,r**6+1),(d,d**3+1)):
        n=sp.rem(n,eq,var)
    return sp.factor(n/den)
assert reduce(poly.subs(P)-q*H)==0
w,a=coords[2],coords[4]
def derivative(*args):return sp.diff(poly,*args).subs(P)
L,M,N=d*d*lam,k*r/(3*lam),-k/(3*lam**2)
dq=L*s*W+(M*z+N*t)*E
linear=derivative(w)*W+derivative(a)*E
dh0=-3*lam*s**2*(L*s*W+N*t*E)
assert reduce(linear-H*dq-q*(dh0-q*dq))==0
R=derivative(w,w)*W**2/2+derivative(w,a)*W*E+derivative(a,a)*E**2/2-dq*dh0
mu=-k/(3*lam**2*d*d)
res=s**2*(3*z**2*W*E+s*t*W*E/r+lam*s*z*W*E+mu*t*z*E**2)
diff=sp.cancel(reduce(R-k*r*d*d*res))
n,den=diff.as_numer_denom()
assert sp.rem(sp.rem(n,q,t),s**4,s)==0
print('PASS: protected sextic, factor derivative, quadratic obstruction in the normal cokernel')
