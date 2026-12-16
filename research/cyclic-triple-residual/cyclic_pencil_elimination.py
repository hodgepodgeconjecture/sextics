"""Exact line-cover elimination and full local checks for nonzero finite beta."""
from functools import lru_cache

import sympy as sp

from cyclic_elliptic_quartics import CurveChart
from cyclic_four_line_dimension import LinearSection, graded_dimensions

r,k,Y,W = sp.symbols('r k Y W')
h = sp.Rational(5,28)
axes = (1,3,4)


def cubic(x,y):
    return (x+y)*(x*x+14*x*y+y*y)/32


def partial(x,y):
    return 3*(x*x+10*x*y+5*y*y)/32


def cover(b,d):
    g = sp.factor(cubic(b,d))
    u,v = sp.factor(partial(b,d)),sp.factor(partial(d,b))
    mixed = sp.factor(b*partial(v,-u)+d*partial(-u,v))
    j = sp.factor(-h*(b-d)/mixed)
    hh = sp.factor(j*cubic(v,-u)+h*(v+u))
    return g,u,v,j,hh


G,u,v,J,H = cover(sp.Integer(1),r)
t,z = J*k,J*k*k
quartic = k**4+H*k**3+1/J**2
A,B = v*Y+W,-u*Y+r*W
P,Q = partial(A,B)+h/J*Y**2,partial(B,A)-h/J*Y**2


def coefficient(f, i):
    return sp.factor(sp.expand(f).coeff(Y,i).coeff(W,2-i))


def vector(f):
    return sp.Matrix([coefficient(f,i) for i in range(3)])


def numerator(f):
    return sp.fraction(sp.factor(f))[0]


def factors(f):
    return [g for g,_ in sp.factor_list(f)[1]]


cross = vector(P).cross(vector(Q))
socle = [sp.factor(a/cross[2]) for a in cross]
assert socle[0]==0 and socle[2]==1
pivots = sp.Matrix.hstack(vector(P),vector(Q))[:2,:]
inverse = pivots.inv().applyfunc(sp.factor)
base_exceptions = (r+1,r-1,r*r+14*r+1,5*r*r+6*r+5)
assert all(any(sp.rem(f,g,r)==0 for g in base_exceptions) for f in factors(numerator(pivots.det())))


def phi(f):
    return sp.factor(vector(f).dot(sp.Matrix(socle)))


def obstruction(axis):
    """The st component of the second residual, after solving the first equations."""
    if axis==4:
        es = et = Y/(2*t)
        ns = nt = (0,0)
    else:
        es = (A+3*B)/8+k*Y/2
        et = -(3*A+B)/8-k*Y/2
        ns = (sp.Rational(1,8),sp.Rational(3,8))
        nt = (-sp.Rational(3,8),-sp.Rational(1,8))

    # On the cover, 1+z^2 = -ztH. Keep the small representative of phi(D).
    den = (z*z-3)/(2*z)
    def corrections(e):
        ell = sp.factor(phi(W*e)/den)
        rhs = W*e-ell*(2*z*Y**2+h*t*(A-B)*Y)
        rr,ss = (inverse*vector(rhs)[:2,:]).applyfunc(sp.factor)
        return ell,rr,ss

    l,rs,ss = corrections(es)
    n,rt,st = corrections(et)
    pp = 3*phi(Y*(A+5*B))/16
    pq = 15*phi(Y*(A+B))/16
    qq = 3*phi(Y*(5*A+B))/16
    def first_derivative(ell,grad,a,b):
        return -socle[1]*(grad[0]*a+grad[1]*b)+ell*h*t*(a-b)
    pieces = [rs*rt*pp,(rs*st+ss*rt)*pq,ss*st*qq,
              first_derivative(l,ns,rt,st),first_derivative(n,nt,rs,ss),
              l*n*t**3*(10+2*h*t/z*phi((A-B)*Y))/3]
    if axis==1:
        pieces.append(-t**2*socle[1]*(n-l)/2)
    return sp.factor(sum(pieces))


def candidate_sets():
    D = phi(2*z*Y**2+h*t*(A-B)*Y)
    error = numerator(D-(z*z-3)/(2*z))
    assert sp.rem(error,numerator(quartic),k)==0
    yield r*u*v, axes
    yield sp.resultant(P.subs(W,1),Q.subs(W,1),Y), axes
    yield z*z-3, axes
    yield phi((A-B)*W)*phi((A-B)**2), (3,)
    e1,e2 = A+3*B+4*k*Y,3*A+B+4*k*Y
    yield sp.expand(e1).coeff(Y)*sp.expand(e2).coeff(W)-sp.expand(e2).coeff(Y)*sp.expand(e1).coeff(W), (1,)
    for axis in (1,4):
        yield obstruction(axis), (axis,)


def ratio_cases():
    cases = {}
    for condition,sector in candidate_sets():
        for eq in factors(numerator(condition)):
            if eq==k:
                continue
            projected = sp.resultant(numerator(quartic),eq,k) if eq.has(k) else eq
            assert projected != 0
            for f in factors(projected):
                if any(sp.rem(f,g,r)==0 for g in base_exceptions):
                    continue
                key = (f,eq)
                cases.setdefault(key,set()).update(sector)
    return cases


# A single place of the ratio field for each irreducible factor. For equations
# involving k all *common* roots at that place are checked, including multiplicities.
places = [(353,0),(131,80),(131,113),(89,16),(89,39),(71,27),
          (719,716),(719,479),(53,35),(53,5),(47,8)]


def local_test(line,axis,p,beta):
    chart = CurveChart(line,axis,prime=p,beta=beta)
    section = LinearSection(axis,chart=chart)
    n = len(section.basis)
    if n==0:
        return 1
    forms = {}
    for d in range(2,7):
        forms[d] = section.coefficients(d)
        dims = graded_dimensions(forms,n,d,p)
        if not dims[-1]:
            return sum(dims)
    raise AssertionError((line,axis,p,beta,dims))


def residue(x,p):
    a,b = sp.fraction(sp.cancel(x))
    return int(a)*pow(int(b),-1,p) % p


def reduce_poly(f,var,p):
    return sp.Poly.from_list([residue(x,p) for x in sp.Poly(f,var).all_coeffs()],var,modulus=p)


@lru_cache(None)
def lifts(b,d,p,eq):
    g,uu,vv,j,hh = [residue(x,p) for x in cover(sp.Integer(b),sp.Integer(d))]
    assert g*j % p
    q = sp.Poly(k**4+hh*k**3+pow(j,-2,p),k,modulus=p)
    common = q.gcd(reduce_poly(eq,k,p))
    assert common.degree()>0
    cubes = {i**3%p:i for i in range(1,p)}
    scale = cubes[-pow(g,-1,p)%p]
    roots = []
    for kk in range(p):
        if common.eval(kk)%p:
            continue
        lin = sp.Poly(k-kk,k,modulus=p)
        while common.rem(lin).is_zero:
            common = common.exquo(lin)
        beta = cubes[j*kk**2%p]
        tt = j*kk % p
        roots.append((beta,(tt*vv%p,scale*b%p,-tt*uu%p,scale*d%p)))
    assert common.degree()==0
    return roots


def verify():
    cases = ratio_cases()
    polys = sorted({f for f,_ in cases},key=lambda f:(sp.degree(f,r),str(f)))
    assert sorted(sp.degree(f,r) for f in polys)==[1,1,1,2,2,2,2,8,18,52,74]
    # Match a listed place to its irreducible factor; require a valid denominator
    # and simple ratio root before transporting the characteristic-zero case.
    targets = {}
    for f in polys:
        possible = [(p,a) for p,a in places if sp.LC(sp.Poly(f,r))%p and
                    f.subs(r,a)%p==0 and sp.diff(f,r).subs(r,a)%p]
        assert possible
        for p,a in possible:
            try:
                rows = [(lifts(1,a,p,eq.subs(r,a)),sector) for (g,eq),sector in cases.items() if g==f]
            except (AssertionError,KeyError,ValueError):
                continue
            break
        else:
            raise AssertionError(f)
        for points,sector in rows:
            for beta,line in points:
                targets.setdefault((p,beta,line),set()).update(sector)
        print('Ratio degree',sp.degree(f,r),'place',(p,a),flush=True)
    for beta,line in lifts(0,1,353,sp.Integer(0)):
        targets.setdefault((353,beta,line),set()).update(axes)
    lengths = [local_test(line,axis,p,beta) for (p,beta,line),sector in targets.items() for axis in sector]
    print('All',len(lengths),'local cuts finite; largest length',max(lengths),flush=True)


if __name__=='__main__':
    verify()
