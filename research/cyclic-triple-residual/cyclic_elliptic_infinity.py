"""Repeated finite mark and a marked simple branch at infinity.

Exact checks for cyclic-elliptic-infinity.md. The first identities work
over the integers. The three conics and their elimination are at five.
"""
import sympy as sp

from cyclic_elliptic_drop import check_identity


x,z,h,c,e,f,g = sp.symbols("x z h c e f g")
s,t,b,a,y = sp.symbols("s t b a y")


def multiplication():
    w,Z = x+z,z+h
    H,R = c*x-e,(e-f)*x-g
    F = z**3+(x+h)*z**2+((h-c)*x+e)*z-c*x*x+f*x+g
    A,p,C = sp.symbols("A p C")
    N = A*A+R*(2*p+h*C)*C
    X = 2*A*p+(x-h)*p*p+2*H*p*C+(R+x*H)*C*C
    U = 2*A*C+p*p+2*x*p*C+(H+h*x)*C*C
    V = A+w*(p+C*Z)
    assert sp.rem(V**2-(N+w*X+w*Z*U),F,z).expand()==0
    k = sp.Symbol("k")
    assert (X-k*U-C**2*(R+(x+k)*(H-(h+k)*k))).subs(p,k*C).expand()==0

    # Coefficients at infinity used in the Z and X components.
    for j in (0,1):
        m = x-j
        r = sp.div(x**3-x,m,x)[0]
        assert sp.div(x**4,r,x)[1].expand().coeff(x)==-j
        leading = sp.div(m*x**5,r,x)[0]
        if j:
            assert leading==x**4-2*x**3+2*x**2-2*x+2
        else:
            assert leading==x**4+x**2+1
            assert sp.gcd(leading,leading.diff(x),x,modulus=5)==1


def conics():
    # Write y=x+s. T is the polynomial part at infinity.
    xx = y-s
    T = sp.Poly(xx**4-2*xx**3+2*xx**2-2*xx+2,y)
    cc = a*t**2
    d = -b-a*T.nth(0)
    K = t+b*d+a*t*T.nth(1)
    r = cc*(T.nth(3)-b)-K
    v = cc*T.nth(2)+(d-cc)*t-b*K

    # Reconstruct the four coefficient equations for X-(p/C)Z.
    X = y**2*(r*y+v)+(y*y+b*y+t)*(cc*y+K)*y-(y*y+b*y+t)*(d*t*y+t*t)/y
    assert sp.expand(X-cc*T.as_expr()+t**3/y)==0
    S = (cc+d)*y**2+(K+d*b+2*t)*y+2*t*b
    # Verify the polynomial part giving 2A before reducing the scalar row.
    P = s+b
    h0 = d-2*P
    e0 = -K-cc*s-(h0+P)*P
    H = cc*xx-e0
    ell = -1/t**2
    C = ell*y
    p = ell*(P*y+t)
    A2 = xx**2-xx+1+S/t**2
    div = xx*(xx+1)
    U = sp.cancel(div*(A2*C+p*p+2*xx*p*C+(H+h0*xx)*C*C)-xx**4*C)
    assert sp.degree(U,y)<=1

    # Compare E directly with 4t^4 times the scalar numerator.
    E = (S*S-(cc+d)**2*T.as_expr()+t**4*(3*xx**2-6*xx)
         +2*t*t*(cc+d)*xx+4*(r*y+v)*(d*y+2*t)*y)
    N = (div*((t*t*A2)**2+4*(r*y+v)*(d*y+2*t)*y)
         -2*t**4*xx**4*A2+4*t**4*(xx-1)*xx**3
         -((cc+d)**2-t**4)*(xx-1)*xx**5)
    assert sp.degree(sp.expand(N-div*E),y)<=2
    poly = sp.Poly(E,y)
    assert poly.degree()==3
    eq = [sp.Poly(poly.nth(i),b,a,s,t,modulus=5).as_expr() for i in (3,2,1)]
    # The two signs in cyclic-elliptic-eighth.md give the same conic solution.
    assert all(u.subs({s:-1,t:3,b:4,a:1})%5==0 for u in eq)
    return eq


def red(u):
    return sp.Poly(u,s,t,modulus=5).as_expr()


def bound(eq):
    rows = []
    for u in eq:
        p = sp.Poly(u,b,a)
        assert p.total_degree()==2
        rows.append([p.coeff_monomial(m) for m in (b*b,b*a,a*a,b,a,1)])
    M = sp.Matrix(rows)
    assert M[0,3]==-2*t
    H = M[:,:3]
    D = red(H.det())
    J = H.adjugate().applyfunc(red)
    # There is a parameter with empty projective fiber.
    sample = {s:2,t:1}
    assert D.subs(sample)%5
    assert list(sp.groebner([u.subs(sample) for u in eq],b,a,modulus=5))==[1]
    # For a positive-dimensional affine fiber we need a point at infinity.
    quad = red(J[0,2]*J[2,2]-J[1,2]**2)
    assert red(D-t**3*D.subs(t,1))==0
    assert red(quad-t**4*quad.subs(t,1))==0
    common = sp.gcd(D,quad,s,t,modulus=5)
    assert red(common-t**3*(s+1)*(s**2-2*s-2))==0
    line = J[2,:]*M[:,3:]
    obstruction = red(line[0]*J[1,2]+line[1]*J[2,2])
    assert sp.gcd(common.subs(t,1),obstruction.subs(t,1),s,modulus=5)==1
    print("No projective solution at (2,1). Exceptional s satisfy (s+1)(s^2-2s-2)=0.")
    print("Only finitely many parameter pairs can have a curve in the fiber.")


if __name__=="__main__":
    check_identity()
    multiplication()
    bound(conics())
