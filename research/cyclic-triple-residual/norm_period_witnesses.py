"""Check period variation at additional normalized exchange boundary charts."""
import sympy as sp
from norm_global_bad_locus import T,beta,coords,k

alpha,r,s,v,q,E,B,G,M,U,z,R,t = sp.symbols('alpha r s v q E B G M U z R t',nonzero=True)

def varying_pencils():
    # The rank-six chart: complete the square, then scale a cubic with
    # leading coefficient a to a monic Weierstrass cubic and depress it.
    kk=k*r*s
    c=s/(3*k*r**2)
    ell=1/r+k*r*alpha**2/(2*s**5)
    a=-4*kk
    f=sp.expand(a*(12*kk*c-6*ell)-27)
    g=sp.expand(a*a*ell**2-3*a*(12*kk*c-6*ell)+54)
    assert (sp.degree(f,alpha),sp.degree(g,alpha))==(2,4)
    # Rational tails: 4a^3/(4a^3+27b^2), using V^3=1.
    Fc=-3*v*kk**2*q**2
    Gc=27*kk**2*q**4
    ratio=sp.factor(Gc**2/Fc**3)
    assert sp.factor(ratio+27*q**2/(v**3*kk**2))==0
    # Coordinate-infinity K3: pull back J^2/I^3 by its degree-two map.
    lam=sp.symbols('lam')
    I=sp.Rational(1296,7)*lam**2
    J=-sp.Rational(34992,49)*lam**2*(4*lam+57)
    value=sp.factor((J**2/I**3).subs(lam,3*q**2/(5-q**2)))
    assert sp.diff(value,q)!=0

def constant_period_boundary():
    # Reconstruct the exchange equation on T=1 from the pinned sextic.
    # R and z are the rescaled affine fiber coordinates. Treat all normal
    # coefficients as chart variables until after extracting the first jets.
    P,Q,NN=sp.symbols('P Q NN')
    line=(t**9*(E*R+G),r+t**30*Q+t**30*P*R,t**5*R,t**7*(R+B),1)
    norm=(v+t**24*U)*t**10*R**2 + t**19*M*R + t**10*NN
    exchange=(t**4*z)**3-3*norm*t**4*z+beta.subs(dict(zip(coords,line)),simultaneous=True)
    poly=sp.Poly(sp.expand(exchange),t)
    assert min(i for (i,),_ in poly.terms())==12
    assert sp.expand(poly.nth(12)-(z**3+k*r*R*(R+B)))==0 and poly.nth(13)==0
    assert sp.expand(poly.nth(14)+3*(v*R**2+NN)*z)==0
    # Binary gradient relations of R^2 T+B R T^2 in degree two.
    ideal=sp.groebner([2*R*T+B*T**2,R**2+2*B*R*T],R,T,domain=sp.QQ.frac_field(B))
    assert ideal.reduce(R**2)[1]==B**2*T**2
    cub=3*E**3+2*r*E**2+6*r**2*E+6*r**3
    W=-k*E*(E+r)**2*(2*E+r)**2/(3*cub)
    reduced=sp.factor(W+k*E*(E+r)/3)
    assert sp.degree(sp.fraction(reduced)[0],E)>0 and reduced!=0

if __name__=='__main__':
    varying_pencils()
    constant_period_boundary()
    print('PASS: rank-six, rational-tail and K3 periods vary; the j=0 endpoint pencil varies transversely.')
