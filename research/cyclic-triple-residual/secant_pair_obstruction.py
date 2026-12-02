"""Check the source trace and the obstructing coefficient on the Fermat-sextic secant family."""
import sympy as sp
from paired_plane_audit import F,coords

s,u,z,c,e,r,W,A,k=sp.symbols('s u z c e r W A k')
X,x,w,y,a,b=coords
diag=sum(i**6 for i in coords)
poly=diag+k*(F/7-diag)*sp.Rational(7,5)
B=c*s+e*u
plane={X:s,x:z,w:u,y:r*z,a:0,b:B}
f=s**6+u**6+k*s**3*u**3+B**6
f1=s**3+u**3
assert sp.expand(poly.subs(plane)-f-(1+r**6)*z**6)==0
for var,expected in ((y,6*r**5*z**5),(b,6*B**5),(a,k*(r*z**2*f1+r*z*s**2*B**2+s*u**3*B))):
    assert sp.expand(sp.diff(poly,var).subs(plane)-expected)==0
# A is binary (independent of z), W is any linear normal velocity.
n,v,l=sp.symbols('n v l')
second=(sp.diff(poly,b,2)*(n*z+v)**2/2+sp.diff(poly,b,a)*(n*z+v)*l+
        sp.diff(poly,a,2)*l**2/2).subs(plane)
assert sp.Poly(second,z).degree()<4
# The chosen rational chord b=2s-u, k=5/7, has two simple factors
# selected by reduction at 13. Work on s=1 for binary arithmetic.
red=lambda expr:sp.Poly(expr,u,modulus=13)
f0=red(f.subs({s:1,c:2,e:-1,k:10}));g=red(u*(u-1))
assert f0.degree()==6 and sp.gcd(f0,f0.diff()).degree()==0
h=f0.exquo(g);f10=red(1+u**3)
inverse=sp.invert(f10,g)
ell=(h*inverse)%g
C2=(f10*ell-h).exquo(g)
assert ell==red(5*u-3) and C2%g==red(-1)
assert (ell*sp.invert(h,g))%g==inverse
r0=5
trace=int(inverse.nth(1))*pow(6*r0*r0,-1,13)%13
assert trace==12 and pow(r0,6,13)==12
print('PASS: exact plane derivatives, ambient z^4 coefficient zero, trace 12 and C2=-1 mod (g,13).')
