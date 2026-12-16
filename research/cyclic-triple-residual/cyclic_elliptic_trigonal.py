"""Three noncollinear marks on a trigonal elliptic curve.

See cyclic-elliptic-trigonal.md. All finite replays use characteristic
five or Z[g]/(g^2-3,5^j). The smooth example is also checked directly
against the protected record through the original modulus 3125.
"""
import numpy as np
import sympy as sp

from cyclic_elliptic_branch import root
from cyclic_elliptic_drop import check_identity, solve
from small_denominator_bound import polynomial


x, z, k, n, m, a, J, b, t = sp.symbols("x z k n m a J b t")
g = sp.symbols("g")
MARKS = (0, 1, -1)
R = x**3-x


def distinct():
    # Linear system with variables L (called L_0 in the note), a/p, b/n.
    u, G, d, N, K, L, A, B = sp.symbols("u G d N K L A B")
    y = 1+k-u
    v = y-u
    r = y/k
    rows = [2*L+G*(A+B),
            L+4*d*u*k+B*r*G+r*G/k,
            L+4*d*u*k+B*G+G/v,
            L+4*d*y*(2*u-1)+G*A-G/v]
    assert sp.expand(rows[2]+rows[3]-rows[0]
                     -4*d*((3*u-1)*k-(2*u-1)*(u-1))) == 0
    M = sp.linear_eq_to_matrix(rows[:3], L,A,B)[0]
    assert sp.cancel(M.det()+G**2*(u-1)/k) == 0
    sol = sp.solve(rows[:3], (L,A,B), dict=True)[0]
    constraint = (L-N-d*(4*u*y-2*k)+2*u*G*A).subs(sol)
    constraint = sp.cancel(constraint.subs(G,K/(1-r)))
    assert sp.cancel(constraint.subs(u,0)+K+N-2*d*k) == 0
    expr = sp.cancel(constraint.subs(k,(2*u-1)*(u-1)/(3*u-1)))
    eq = sp.Poly(sp.cancel(2*(u-1)*(3*u-1)*expr), u)
    assert eq.degree() == 5 and eq.LC() == 64*d
    print("Distinct roots: one scalar equation of degree five, or a linear equation.")


def model():
    # Coefficients obtained by expanding F(x,n/h) after clearing h^3.
    h = x+k
    d = -2*m
    b0 = (-2*J*k**3+2*J*k-3*k**2*n+n)/(2*n**2)
    e0 = (6*J*k**2-2*J-2*a*n**2+8*k**2*m*n+3*k*n)/(2*n)
    f0 = -3*J*k-6*k*m*n-n/2
    A = a*h+b0
    B = d*x*(x-k)+e0
    F = z**3+A*z**2+B*z+(J-n*d)*h+f0
    Q = x**4/2+m*x**3+(-k/2-m)*x+(k**2-1)/2
    U = h*(z**2+A*z+B)+n*(z+A)+Q
    relation = n**2-(k**3-k)/2
    assert sp.cancel(h**3*F.subs(z,n/h)-(J*h-n/2)*R-n*relation) == 0
    assert sp.cancel(h*Q-n**2+relation-R*(x**2/2+(m+k/2)*x+k*m+sp.Rational(1,2))) == 0
    # The remaining high terms after reducing by the cubic vanish.
    W = sp.rem(U**2-x**4*U+R*x**3+x**5*R/4, F, z)/2
    for (i,j), c in sp.Poly(W,x,z).terms():
        if i+j > 4:
            num, den = sp.fraction(sp.cancel(c))
            assert not den.has(m) and sp.rem(num,m**2+sp.Rational(3,4),m) == 0
    b0 = (a*n*k+4*k**3*m-sp.Rational(1,2)+J*(k**3+k)/n)/2
    t0 = (a*n+(6*k**2-2)*m+J*(3*k**2-1)/n)/2
    for i in MARKS:
        value = U.subs({x:i,z:n/(k+i)})
        err = sp.fraction(sp.cancel(value-i**4-2*(b0+t0*i+sp.Rational(i*i,4))))[0]
        assert sp.rem(err,relation,n) == 0
    assert sp.rem(sp.fraction(sp.cancel(
        n*J-(k*t0-b0)/2+n**2*m+sp.Rational(1,8)))[0],relation,n) == 0
    print("Double root: cubic, quartic and three marked values verified.")
    return F, U, W


def test_finiteness():
    # In F_5, 1/2=3, 1/4=4, 1/8=2, gamma=-1/8=3.
    n2 = 3*(k**3-k)
    nJ = 3*(k*t-b)-n2*m-2
    E = []
    for i in MARKS:
        h = k+i
        rp = 3*i*i-1
        beta = b+t*i+4*i*i
        val = 2*beta+i**4
        eq = (rp*h*h*beta**3*(3+beta)-2*val*((-t**5-4*k)*h*h+3*n2)
              -rp*(nJ*h-3*n2))
        E.append(sp.Poly(eq,b,t,k,m,modulus=5).as_expr())
    # The leading b-scalings and next two terms control infinity in t.
    B, s = sp.symbols("B s")
    for i, eq in zip(MARKS,E):
        scaled = sp.cancel(s**20*eq.subs({b:B/s**5,t:1/s**3}))
        expect = (k+i)**2*((3*i*i-1)*(B**4+4*i*B**3*s**2)+4*B+4*i*s**2)
        assert sp.Poly(sp.rem(scaled-expect,s**3,s),s,B,k,m,modulus=5).is_zero
    spec = [e.subs(k,2) for e in E]
    rr = [sp.resultant(spec[0], e, b) for e in spec[1:]]
    assert all(sp.Poly(f,t,m,modulus=5).degree(t) == 26 for f in rr)
    assert list(sp.groebner([*rr,m*m-3],t,m,modulus=5)) == [1]
    print("Both resultants have degree 26 and no common root at k=2.")
    return E


def mod(y, precision=5):
    num, den = sp.fraction(sp.together(sp.cancel(y)))
    num = sp.rem(num,g**2-3,g)
    den = sp.rem(den,g**2-3,g)
    d0, d1 = int(den.subs(g,0)), int(den.coeff(g))
    fac = pow(d0**2-3*d1**2,-1,precision)
    expr = sp.rem(num*(d0-d1*g)*fac,g*g-3,g)
    return sp.Poly(expr,x,z,g,modulus=precision).as_expr()


def vec(y, degree, precision=5):
    p = sp.Poly(mod(y,precision),x,z,g,modulus=precision)
    assert all(i+j<=degree and j<=2 for i,j,l in p.monoms())
    return np.array([[int(p.nth(i,j,l)) % precision for j in range(3)
                      for i in range(degree+1-j)] for l in range(2)],dtype=np.int64)


def block(A):
    return np.block([[A[0],3*A[1]],[A[1],A[0]]])


def example(model_data, eqs):
    sub = {k:2,n:g,m:g,a:0,J:-1}
    F, U, W = [mod(y.subs(sub)) for y in model_data]
    assert list(sp.groebner([F,F.diff(x),F.diff(z),g*g-3],x,z,g,modulus=5)) == [1]
    assert mod(sp.discriminant(z**3-2*g*z,z)) != 0
    assert all(mod(sp.discriminant(F.subs(x,i),z)) != 0 for i in MARKS)
    assert [mod(e.subs({k:2,t:0,b:1+g,m:g})) for e in eqs] == [1-g,1,g-1]

    # Lift the cubic by a binary correction so the three chosen points
    # stay fixed. Quartic numerators vanish at the six complementary points.
    lifted = F
    basis = [R,x*R,z*R]
    for i, zi in zip(MARKS,(-2*g,2*g,g)):
        assert mod(U.subs({x:i,z:zi})) != 0
        h = sp.div(R,x-i,x)[0]
        lifted -= F.subs({x:i,z:zi})*h/(3*i*i-1)
    assert mod(lifted-F) == 0
    for i, zi in zip(MARKS,(-2*g,2*g,g)):
        quotient, rem = sp.div(lifted.subs(x,i),z-zi,z)
        assert rem == 0
        basis.append(sp.div(R,x-i,x)[0]*quotient)
    return prepare(lifted,basis,U,W)


def two_at_zero():
    # A second chart. At x=0 omit z=s and take both other points.
    s = sp.Symbol("s")
    H = a*x+b
    D = -2*m*x*(x-1)+sp.Rational(1,2)-s**2-b*s
    F = z**3+H*z**2+D*z+s*(x-1)/2
    U = (x+1)*(z**2+H*z+D)+(x**2-1)*(x**2/2+m*x+sp.Rational(1,2))
    W = sp.rem(U**2-x**4*U+R*x**3+x**5*R/4,F,z)/2
    assert sp.expand(F.subs(x,0)-(z-s)*(z**2+(b+s)*z+sp.Rational(1,2))) == 0
    assert sp.expand(U.subs({x:0,z:s})) == 0
    assert sp.expand(U.subs(x,-1)) == 0
    assert sp.expand(z*U.subs(x,1)-2*F.subs(x,1)) == 0
    for (i,j), c in sp.Poly(W,x,z).terms():
        if i+j>4:
            assert sp.rem(c,m**2+sp.Rational(3,4),m) == 0
    sub = {a:0,b:0,s:2,m:g}
    lifted = F.subs(sub)
    F, U, W = mod(lifted),mod(U.subs(sub)),mod(W.subs(sub))
    assert list(sp.groebner([F,F.diff(x),F.diff(z),g*g-3],x,z,g,modulus=5)) == [1]
    assert mod(sp.discriminant(z**3-2*g*z,z)) != 0
    assert all(mod(sp.discriminant(F.subs(x,i),z)) != 0 for i in MARKS)
    assert list(sp.groebner([z**2+2*z+3,U.subs(x,0),g*g-3],z,g,modulus=5)) == [1]
    assert mod(U.subs({x:1,z:0})) != 0
    basis = [R,x*R,z*R,(x**2-1)*(z-2),z*(x**2-1)*(z-2),
             x*(x+1)*sp.cancel(lifted.subs(x,1)/z)]
    return prepare(lifted,basis,U,W)


def zero_conditions(j):
    # With s omitted at zero, k=b+s. Reduce in the two marked roots
    # at zero and eliminate a from the two coefficients of the remainder.
    s = sp.Symbol("s")
    quad = z**2+k*z+3*j
    e = 3*j-s*k
    beta = 3*(-j*s*z-j*s*k-3)
    beta1 = j*e-3

    def red(v):
        return sp.Poly(v,z,a,s,k,m,modulus=5).as_expr()

    def rem(v):
        return red(sp.rem(red(v),quad,z))

    l0 = rem(-beta**5)
    lz = l0.coeff(z)
    lx = red(j*(-beta1**5-l0.subs(z,0)))
    fz = 3*z*z+2*(k-s)*z+e
    fx = a*z**2+2*m*j*z+3*s
    p = rem(-fz*beta**2*(3+beta)-4*(lx*fz-lz*fx))
    q = red(2*beta1**3*(3+beta1)-4*j*(lx*e-lz*3*s))
    c, d = p.coeff(z), p.subs(z,0)
    assert sp.Poly(p,a).degree()==1 and red(d.coeff(a)-3*j*lz)==0
    det = red(c.coeff(a)*d.subs(a,0)-c.subs(a,0)*d.coeff(a))
    assert sp.Poly(det,k).degree()==11 and red(det.coeff(k,11)-j*s**11)==0
    assert sp.Poly(q,k).degree()==6 and red(q.coeff(k,6)-2*j*s**6)==0
    assert red(q.subs(s,0))==-2*j
    assert list(sp.groebner([m*m-3,det.subs(s,1),q.subs(s,1)],k,m,modulus=5))==[1]
    print("Two at zero, one at", j, "degrees 11 and 6, no common root at s=1.")


def prepare(lifted,basis,U,W):
    H = np.stack([vec(y,4,3125) for y in basis],axis=2)
    w = []
    for y in (x*R,R,U,3*R,W,sp.Integer(0)):
        rank, sol = solve(block(H),vec(y,4).flatten())
        assert rank == 12 and sol is not None
        w.append(sol.reshape(2,6))
    return np.stack(w,axis=1).reshape(2,36), H, vec(lifted-z**3,3,3125)


def conv(a,b,N):
    c = np.convolve
    return np.array([c(a[0],b[0])+3*c(a[1],b[1]),
                     c(a[0],b[1])+c(a[1],b[0])]) % N


def equations(w,H,f,precision):
    """Evaluate the original sextic with r^6 cleared, then divide by five."""
    N = 5*precision
    assert 3125 % N == 0
    sections = w.reshape(2,6,6)
    V = block(H) @ np.vstack(sections.transpose(0,2,1)) % N
    u,q,v,A,B,C = V.reshape(2,12,6).transpose(2,0,1)
    j = root(-1,2,N)
    coords = np.array([u,v,q-5*B,j*(u+5*A),j*q,-j*(v+5*C)]) % N
    # Kronecker substitution with stride 25 since the degree is at most 24.
    rows = np.zeros((6,2,53),dtype=np.int64)
    rows[:,:,[i+25*l for l in range(3) for i in range(5-l)]] = coords
    F = np.zeros((2,325),dtype=np.int64)
    for powers,c in polynomial.items():
        U = np.array([[c],[0]],dtype=np.int64)
        for row,times in zip(rows,powers):
            for _ in range(times):
                U = conv(U,row,N)
        F[:,:U.shape[1]] += U
    F = F.reshape(2,13,25)
    for h in range(12,2,-1):
        for l,D in enumerate((f[:,:4],f[:,4:7],f[:,7:9])):
            U = conv(F[:,h] % N,D % N,N)
            assert not U[:,25:].any()
            F[:,h-3+l] -= U[:,:25]
    out = np.hstack([F[:,l,:25-l] for l in range(3)]) % N
    assert not (out % 5).any()
    return out//5


def lift(w,H,f):
    base = equations(w,H,f,25)
    assert not (base % 5).any()
    cols = []
    for d in np.eye(36,dtype=np.int64):
        y = equations(w+5*np.vstack([d,d*0]),H,f,25)
        cols.append((y-base) % 25//5)
    jac = block(np.stack(cols,axis=2)) % 5
    assert solve(jac)[0] == 66
    assert solve(jac[:,list(range(30))+list(range(36,66))])[0] == 54
    for power in (5,25,125):
        y = equations(w,H,f,5*power)
        assert not (y % power).any()
        _, correction = solve(jac,-y.flatten()//power)
        assert correction is not None
        w += power*correction.reshape(2,36)
    assert not equations(w,H,f,625).any()
    print("Smooth example over F_25. Ranks 27, 33. Original record zero modulo 3125.")



if __name__ == "__main__":
    check_identity()
    distinct()
    lift(*example(model(),test_finiteness()))
    print("The three later incompatibilities are 1-g, 1, g-1.")
    print("Two at zero and one at 1:")
    lift(*two_at_zero())
    for j in (1,-1):
        zero_conditions(j)
