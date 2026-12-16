"""Exact elimination and smooth lifts in cyclic-elliptic-sign.md.

Work in characteristic five. The polynomials for the three marked
constraints are evaluated on the original cubic and its quartic, with
the constant term of the latter retained also on the doubled fiber.
"""
import numpy as np
import sympy as sp

from cyclic_elliptic_drop import check_identity

a, s, k, z, m, x = sp.symbols("a s k z m x")
EXPECTED = {(1, 0): 64, (-1, 0): 48, (1, -1): 60, (-1, 1): 56,
            (0, 1): 76, (0, -1): 80}


def distinct():
    """Use x -> -x if necessary so j=1 in the reduced equation."""
    d, N, K, A, B = sp.symbols("d N K A B")
    h = k+1
    for i in (0, -1):
        o = -1-i
        c = -o*k
        P2 = -k*K
        H = A*x+B
        D = d*(x*x-h*x+h*h-c)+N-2*A
        E = d*(-x+2*h+o)
        # Cubic divided by p and quartic at 1, in z = original z / p.
        F = P2*z**3+H*z**2+D*z+E
        U = ((x*x+h*x+c)*(P2*z**2+H*z+D)
             +(x-o)*(P2*z+H)+(K if i == -1 else 0))
        first = h*(N+d*(h*h-2*c)-2*A)+2*(-o*A+B)
        second = sp.cancel(k*F.subs({x:i, z:1/k}))
        assert sp.cancel(sp.linear_eq_to_matrix([first,second],A,B)[0].det()-2) == 0
        sol = sp.solve([first,second],(A,B),dict=True)[0]
        f, u = [sp.cancel(y.subs(x,1).subs(sol)) for y in (F,U)]
        res = sp.Poly(sp.cancel(sp.resultant(f,u,z)), k)
        assert res.degree() == 7
        assert res.LC() == (8 if i == 0 else 4)*K**3*d**2
        print("Distinct roots at infinity, singleton", i, "resultant degree", res.degree())

    # In the collinear case n=h=0, (U_1-U_0-1) is mu+M.
    mu, M = sp.symbols("mu M")
    D0 = -(1-2*mu)*k-2*M-2*A
    U0 = k*D0
    U1 = 3*(mu+M)+2*A+(1+k)*(D0+1-2*mu)
    assert sp.expand(U1-U0-1-mu-M) == 0


def model(j,i):
    o = -i-j
    d = -2*m
    Q = x**4/2+m*x**3+(sp.Rational(j,2)-m)*x
    if j == 0:
        Q -= sp.Rational(1,2)
    T = -Q.subs(x,j)/(j-o)
    Z = z**2+k*z+T
    H = a*(x-j)+k-s
    D = d*(x-j)*(x+j+o)+T-s*k
    E = s*(x-i)/2
    F = z**3+H*z**2+D*z+E
    U = (x-o)*(z**2+H*z+D)+Q
    r = x**3-x
    W = sp.rem(U**2-x**4*U+r*x**3+x**5*r/4,F,z)/2
    assert sp.expand(F.subs(x,j)-(z-s)*Z) == 0
    assert sp.expand(U.subs(x,j)-(j-o)*(Z-s*(z+k)-T)) == 0
    assert sp.expand(U.subs({x:j,z:s})) == 0
    assert sp.expand(U.subs(x,o)) == 0
    assert sp.expand(z*U.subs(x,i)-(i-o)*F.subs(x,i)) == 0
    for (u,v),c in sp.Poly(W,x,z).terms():
        if u+v>4:
            assert sp.rem(c,m**2+sp.Rational(3,4),m) == 0
    w2 = sp.expand(W).coeff(z,2).coeff(x,2)
    w1 = sp.expand(W).coeff(z,1).coeff(x,3)
    assert sp.expand(2*w2-(j+T-s*k)) == 0
    assert sp.expand(w1-a*w2+s/4) == 0
    return F,U,T,Z


def mod5(expr):
    num, den = sp.fraction(sp.together(expr))
    return sp.Poly(num*pow(int(den),-1,5),z,a,s,k,m,modulus=5).as_expr()


def conditions(j,i):
    o = -i-j
    F,U,T,Z = model(j,i)
    T, Z = int(mod5(T)), mod5(Z)

    def rem(y):
        return mod5(sp.rem(mod5(y),Z,z))

    val = rem(U.subs(x,j))
    assert mod5(val+(j-o)*(s*(z+k)+T)) == 0
    beta = rem(3*(val-j**4))
    single = mod5(3*(U.subs({x:i,z:0})-i**4))
    ell = rem(-beta**5)
    lz = ell.coeff(z)
    lx = mod5(pow(j-i,-1,5)*(ell.subs(z,0)+single**5))
    deriv = lx*F.diff(z)-lz*F.diff(x)
    p = rem((3*j*j-1)*F.diff(z).subs(x,j)*beta**3*(3+beta)
            -2*val*deriv.subs(x,j))
    q = mod5((3*i*i-1)*single**3*(3+single)
             -2*(i-o)*deriv.subs({x:i,z:0}))
    p0,p1 = p.subs(z,0),p.coeff(z)
    assert sp.degree(p,a)==1 and not q.has(a)
    assert mod5(p0.coeff(a)-2*(j-o)*T**2*lz) == 0
    det = mod5(p1.coeff(a)*p0.subs(a,0)-p1.subs(a,0)*p0.coeff(a))
    assert sp.degree(det,k)==12 and sp.degree(q,k)==6
    assert all(len(sp.Poly(y.coeff(k,r),s).terms())==1 and
               sp.degree(y.coeff(k,r),s)==r for y,r in ((det,12),(q,6)))
    return p0,p1,q,det,T


class Field:
    """One finite extension at a time. All arrays store coefficients mod 5."""
    @classmethod
    def set_modulus(cls, f):
        assert f.is_irreducible
        cls.f = f
        cls.n = f.degree()
        coeffs = np.array([int(v)%5 for v in f.all_coeffs()[::-1]],np.int64)
        cls.r = np.zeros((2*cls.n-1,cls.n),dtype=np.int64)
        cls.r[:cls.n] = np.eye(cls.n,dtype=np.int64)
        for i in range(cls.n,2*cls.n-1):
            y = cls.r[i-1]
            cls.r[i] = (np.r_[0,y[:-1]]-y[-1]*coeffs[:-1])%5

    def __init__(self,v):
        self.v = v%5 if isinstance(v,np.ndarray) else self.r[0]*(int(v)%5)

    def __add__(self,y):
        if not isinstance(y,Field):
            y = Field(y)
        return Field(self.v+y.v)

    __radd__ = __add__

    def __neg__(self):
        return Field(-self.v)

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return (-self)+y

    def __bool__(self):
        return bool(self.v.any())

    def __mul__(self,y):
        if not isinstance(y,Field):
            return Field(self.v*(int(y)%5))
        return Field(np.convolve(self.v,y.v)@self.r)

    __rmul__ = __mul__

    def __pow__(self,n):
        assert n>=0
        a,v = self,Field(1)
        while n:
            if n%2:
                v *= a
            a *= a
            n //= 2
        return v

    def inv(self):
        p = sp.Poly.from_list(self.v[::-1].tolist(),s,modulus=5)
        q = p.invert(self.f)
        y = Field(np.array([int(q.nth(i)) for i in range(self.n)]))
        assert not self*y-1
        return y

    def __truediv__(self,y):
        return self*y.inv()


def evaluate(f,**d):
    variables = [sp.Symbol(x) for x in d]
    v = Field(0)
    for powers,c in sp.Poly(f,*variables,modulus=5).terms():
        row = Field(c)
        for y,i in zip(d.values(),powers):
            if i:
                row *= y**i
        v += row
    return v


def trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly


def gcd(u,v):
    while v:
        w = v[-1].inv()
        while len(u)>=len(v):
            t = u[-1]*w
            n = len(u)-len(v)
            for i in range(len(v)):
                u[i+n] -= t*v[i]
            trim(u)
        u,v = v,u
    return u


def rank(rows):
    h = 0
    for c in range(len(rows[0])):
        pivot = next((i for i in range(h,len(rows)) if rows[i][c]),None)
        if pivot is None:
            continue
        rows[pivot],rows[h] = rows[h],rows[pivot]
        inv = rows[h][c].inv()
        for i in range(h+1,len(rows)):
            if rows[i][c]:
                t = rows[i][c]*inv
                rows[i] = [x-t*y for x,y in zip(rows[i],rows[h])]
        h += 1
    return h


def exps(n):
    return [(i,j) for i in range(n+1) for j in range(n-i+1)]


def smooth(A,B,D,H,E,C,T):
    # Homogeneous cubic with affine expression
    # z^3+(A*x+B)*z^2+(D*x^2+H*x+E)*z+C*x+T.
    F = {(0,3):Field(1),(1,2):A,(0,2):B,(2,1):D,(1,1):H,(0,1):E,(1,0):C,(0,0):T}
    derivatives = [{(u-1,v):u*c for (u,v),c in F.items() if u},
                   {(u,v-1):v*c for (u,v),c in F.items() if v},
                   {(u,v):(3-u-v)*c for (u,v),c in F.items() if u+v<3}]
    rows = [[d.get((u-x,v-y),Field(0)) for u,v in exps(4)]
            for d in derivatives for x,y in exps(2)]
    return rank(rows)==15


def seed_check(j,i,data,S,K,M):
    p0,p1,q,det,T = data

    def ev(poly):
        return evaluate(poly,s=S,m=M,k=K)

    assert S and not M*M-3 and not ev(det) and not ev(q)
    assert ev(p0.coeff(a))
    A = -ev(p0.subs(a,0))/ev(p0.coeff(a))
    assert all(not evaluate(f,s=S,m=M,k=K,a=A) for f in (p0,p1))
    assert ev(det.diff(k))*ev(q.diff(s))-ev(det.diff(s))*ev(q.diff(k))

    o = -j-i
    D = -2*M
    H = D*o
    B = K-S-j*A
    E = T-S*K-D*j*j-H*j
    C = 3*S
    if not A*A-4*D:
        return False
    assert D*i*i+H*i+E
    assert K*K-4*T and S*S+S*K+T
    for t in [0,1,-1]:
        u,v,w = A*t+B,D*t*t+H*t+E,C*(t-i)
        assert u*u*v*v-4*v**3-4*u**3*w-27*w*w+18*u*v*w
    assert smooth(A,B,D,H,E,C,-i*C)
    assert j+T-S*K
    return True


def simple_factor(j,i,data,rr,f):
    p0,p1,q,det,T = data
    Field.set_modulus(f)
    S = Field(Field.r[1])
    M = -evaluate(rr.coeff(m,0),s=S)/evaluate(rr.coeff(m),s=S)

    def poly_in_k(g):
        return trim([evaluate(c,s=S,m=M) for c in sp.Poly(g,k).all_coeffs()[::-1]])

    linear = gcd(poly_in_k(q),poly_in_k(det))
    assert len(linear)==2
    K = -linear[0]/linear[1]
    return f.degree() if seed_check(j,i,data,S,K,M) else 0


def repeated_factor(j,i,data,f):
    p0,p1,q,det,T = data
    w = sp.Symbol('w')
    unit = (k*k-4*T)*(s*s+k*s+T)
    stage = sp.groebner([m*m-3,f.as_expr(),q,det],k,m,s,modulus=5)
    gb = list(sp.groebner([*stage,w*unit-1],w,k,m,s,modulus=5))
    if gb==[1]:
        return 0
    assert (j,i)==(0,-1) and f.as_expr()==s**2-2
    assert gb==[2*m+w-2,k-m*s-2*s,m**2+2,s**2-2]
    Field.set_modulus(f)
    S = Field(Field.r[1])
    for M in [S*2,-S*2]:
        assert seed_check(j,i,data,S,M*S+2*S,M)
    return 4


def census(j,i):
    data = conditions(j,i)
    p0,p1,q,det,T = data
    res = sp.resultant(q,det,k)
    rr = sp.Poly(sp.rem(res,m*m-3,m),m,s,modulus=5).as_expr()
    norm = sp.Poly(rr.coeff(m,0)**2-3*rr.coeff(m)**2,s,modulus=5)
    assert norm.degree()==(268 if i==0 else 300)
    simple = extra = excluded = 0
    for f,multiplicity in norm.factor_list()[1]:
        if f.nth(0)==0:
            continue
        if multiplicity==1:
            count = simple_factor(j,i,data,rr,f)
            simple += count
            excluded += f.degree()-count
        else:
            extra += repeated_factor(j,i,data,f)
    assert excluded==(4 if (j,i)==(-1,0) else 0)
    assert simple+extra==EXPECTED[j,i]
    print("Doubled", j, "singleton", i, "norm degree", norm.degree(),
          "simple factors", simple, "other", extra, "ramified infinity", excluded)
    return simple+extra


if __name__=="__main__":
    check_identity()
    distinct()
    total = sum(census(j,i) for j,i in EXPECTED)
    assert total==384
    print(total,"normalized parameters,",total//2,"images,",18*total//2,"after the group.")
