"""Exact charts over the common origin of the shared junction."""
import sympy as sp

from norm_global_bad_locus import C, coords, S, T, coeffs, k
from norm_new_family_normalizations import numerator_bounds
from norm_shared_junction import build

t, s, m, n, e, p, q, r, h, d, U, M, N, v, z = sp.symbols(
    't s m n e p q r h d U M N v z')


def incidence(entries, parameters, orders, trade=None):
    """Pull back all seven coefficients and divide by the indicated monomials."""
    xs, xt, at, bt, u, mid, last = entries
    line = [(xs, xt), (1, 0), (0, 1), (r, at), (t, bt)]
    uc = (u, mid, v + last)
    frame = dict(zip(coords, (aa*S + bb*T for aa, bb in line)))
    norm = uc[0]*S**2 + uc[1]*S*T + uc[2]*T**2
    full = coeffs(C.subs(frame, simultaneous=True) - norm**3 + (v**3-1)*T**6, 6)
    initial = []
    for f, powers in zip(full, orders, strict=True):
        poly = sp.Poly(f, t).exquo(sp.Poly(t**powers[0], t))
        value = poly.as_expr()
        if trade is not None:
            value = sum(c*t**(i%3)*trade**(i//3) for (i,), c in poly.terms())
        divisor = sp.prod(var**power for var, power in zip(parameters[1:], powers[1:]))
        value = sp.Poly(value, *parameters).exquo(sp.Poly(divisor, *parameters))
        initial.append(value.coeff_monomial(1))
    return sp.Matrix(initial), line, uc


def same(a, b):
    assert sp.cancel(a-b) == 0


def sheet_entries(elliptic, s_coord, leading):
    weights = (2,8,6,7,24,30,36) if elliptic else (5,11,12,7,30,36,42)
    s_powers = (1,3,2,2,8,10,12)
    return [t**a*s_coord**b*c for a,b,c in zip(weights,s_powers,leading,strict=True)]


def genus10_attachment(elliptic):
    # s is p in the elliptic chart, P in the central chart.
    orders = (0,6,12,18,24,30,36) if elliptic else (0,12,18,24,30,36,42)
    entries = sheet_entries(elliptic,s,(1,q,h,d,U,M,N))
    eq, _, _ = incidence(entries,(t,s),zip(orders,range(0,13,2)))
    same(eq[0],r**6+1)
    same(eq[1].diff(h),6*r**5)
    assert eq[4:,:].jacobian((U,M,N)) == -3*v**2*sp.eye(3)
    h0 = sp.solve(eq[1],h)[0]
    eq2 = eq[2].subs(h,h0)
    same(eq2.diff(q),2*k*r)
    q0 = sp.solve(eq2,q)[0]
    residual = sp.factor(eq[3].subs(q,q0).subs(h,h0))
    if elliptic:
        delta = sp.Symbol('delta')
        num, den = sp.cancel(residual.subs(d,r*delta)).as_numer_denom()
        Q = 169344*delta**2-15120*delta+1525
        same(sp.rem(num,r**6+1,r),-5*Q)
        assert sp.gcd(den,r**6+1)==1 and sp.discriminant(Q,delta)!=0
        # W at s=0 from the previous elliptic normalization, delta_old=s^2*delta.
        W = (-338688*delta+15120)/(1680*sp.sqrt(3))
        same(sp.rem(W**2+95,Q,delta),0)
    else:
        same(residual,k*d**2*(441*d**2+28*d*r-8*r**2)/(4*r))
        quad = 441*d**2+28*d*r-8*r**2
        assert sp.factor(sp.discriminant(quad,d)) == 14896*r**2
        # z=q/d, inverse transition to central component's normalization
        slope = sp.cancel(q0/d)
        same(sp.rem(3*slope**2+4*slope-5,quad,d),0)


def central_component():
    entries = (t**5*p,t**11*q,t**12*h,t**7*d,t**30*U,t**36*M,t**42*N)
    orders = (0,12,18,24,30,36,42)
    eq,line,uc = incidence(entries,(t,),[(i,) for i in orders])
    same(eq[0],r**6+1)
    same(eq[1].diff(h),6*r**5)
    assert eq[4:,:].jacobian((U,M,N)) == -3*v**2*sp.eye(3)
    A = 21*d**2/r + r**2*d*q + 2*p**2*d + 2*p*q
    B = 28*d**3/r + d**2*p**2 + 4*d*p*q + q**2
    same(eq[2],k*r*A)
    same(eq[3],k*r*B)
    f = z**2+4*z+1
    g = 5-4*z-3*z**2
    D = -r*p**2*f/28
    same(B.subs(q,z*p*d)/(p**2*d**2), f+28*d/(r*p**2))
    same((A.subs(q,z*p*d)/d).subs(d,D),p**2*(7*g-r**3*z*p*f)/28)
    P = 7*g/(r**3*z*f)
    assert sp.gcd(z*f,g)==1
    assert sp.discriminant(f,z)!=0 and sp.discriminant(g,z)!=0
    # Coordinate u=1/z verifies regularity also where p=0 and d is a unit.
    w = sp.Symbol('w')
    pc = P.subs(z,1/w)
    dc = D.subs({p:P}).subs(z,1/w)
    qc = sp.cancel(pc*dc/w)
    pinf,dinf,qinf = [sp.cancel(a).subs(w,0) for a in (pc,dc,qc)]
    assert pinf==0 and dinf!=0 and qinf!=0
    minor = sp.Matrix([A,B]).jacobian((d,q)).det()
    assert sp.factor(minor.subs({p:pinf,d:dinf,q:qinf}))!=0
    # Compare the old d-axis coordinate q_old/d_old at z=0.
    same(sp.cancel(z*P).subs(z,0),35/r**3)
    same((D/p**2).subs(z,0),-r/28)
    same(sp.rem((-4*z-2)**2-12*z**2,f,z),0)
    canonical = sum((5,11,12,7,30,36,42))-sum(orders)
    audit = numerator_bounds(line,uc,canonical)
    assert audit['minima']=={'old_0':35,'old_1':34,'K3':32,'coordinate':17}


def repeated_axis():
    # The s-chart of the secondary (1,2,3) extraction leaves this
    # quadratic residual along the double sheet, for every finite s=P.
    entries = (t**5*s,t**11*s**3*q,t**12*s**2*h,t**7*s**2*d,
               t**30*s**8*U,t**36*s**10*M,t**42*s**12*N)
    # Both analytic elliptic branches lift all original coordinates.
    lift = (1,t**6*q,h,t**6*d,t**18*U,t**24*M,t**30*N)
    assert sheet_entries(False,s,lift)==sheet_entries(True,t**3*s,(1,q,h,d,U,M,N))
    # Keep s as a coefficient to inspect the entire initial fiber.
    orders = (0,12,18,24,30,36,42)
    eq,_,_ = incidence(entries,(t,),[(i,) for i in orders])
    A,B = (sp.cancel(eq[i]/(k*r*s**(2*i))) for i in (2,3))
    q0 = sp.solve(A,q)[0]
    same(A.diff(q).subs(d,0),2)
    same(sp.cancel(B.subs(q,q0)/d**2).subs(d,0),-2)
    # At P=0 in the complementary weighted plane, the two initial
    # equations are 21*D^2/r and 28*D^3/r + Q^2. They have no point.
    P,D,Q = sp.symbols('P D Q')
    weights = {P:t*P,D:t**2*D,Q:t**3*Q}
    aa = 21*D**2/r+r**2*D*Q+2*P**2*D+2*P*Q
    bb = 28*D**3/r+D**2*P**2+4*P*D*Q+Q**2
    same(sp.expand(aa.subs(weights,simultaneous=True)).coeff(t,4).subs(P,0),21*D**2/r)
    same(sp.expand(bb.subs(weights,simultaneous=True)).coeff(t,6).subs(P,0),28*D**3/r+Q**2)


def rational_overlap():
    # t^3=s*e.  Here s=p_first and q_first=s^2*q, d_first=s*d.
    entries = (t**2*s,t**5*s**2*q,t**6*s**2*h,t**4*s*d,
               t**15*s**5*U,t**18*s**6*M,t**24*s**6*N)
    ell = sheet_entries(True,s,(1,q,h,d,U,M,N))
    lift = {q:t**3*s*q,d:t**3*s*d,U:t**9*s**3*U,M:t**12*s**4*M,N:t**12*s**6*N}
    assert [f.subs(lift,simultaneous=True) for f in entries]==ell
    eq,_,_ = incidence(entries,(t,s),zip((0,6,9,12,15,18,24),(0,2,3,4,5,6,6)),s*e)
    A,B = [sp.cancel(f.subs(e,0)/(k*r)) for f in eq[2:4]]
    same(A.subs(q,z*d)/d,r**2*d*z+2+2*z)
    same(B.subs(q,z*d)/d**2,z**2+4*z+1)
    assert eq[0]==r**6+1 and eq[1].diff(h)==6*r**5
    assert eq[4:,:].jacobian((U,M,N))==-3*v**2*sp.eye(3)
    q_elim = sp.solve(A,q)[0]
    same(sp.cancel(B.subs(q,q_elim)/d**2).subs(d,0),-2)
    # Both roots give units in the equations eliminating d and z.
    assert sp.gcd(z*(1+z)*(2*z+4),z**2+4*z+1)==1


def quotient_overlap():
    # Unrefined d-chart: the residual equations uniquely determine q', e'.
    entries = (t**2*n*m,t**5*n**2*q,t**6*n**2*h,t**4*n,
               t**15*n**5*U,t**18*n**6*M,t**24*n**6*N)
    eq,_,_ = incidence(entries,(t,n),zip((0,6,9,12,15,18,24),
                            (0,2,3,4,5,6,6)),n*e)
    at_axis = eq.subs({m:0,e:0,q:0})
    same(eq[2:4,:].jacobian((q,e)).det().subs({m:0,e:0,q:0}),28*k**2*r**3)
    same(at_axis[1].diff(h),6*r**5)
    assert at_axis[4:,:].jacobian((U,M,N))==-3*v**2*sp.eye(3)
    # m=p_first/d_first, n=d_first, and t^3=m^2*n*e.
    entries = (t**2*m*n,t**5*m**2*n**2*q,t**6*m*n**2*h,t**4*n,
               t**15*m**2*n**5*U,t**18*m**2*n**6*M,t**24*n**6*N)
    eq,_,_ = incidence(entries,(t,m,n),zip((0,6,9,12,15,18,24),
                            (0,1,2,2,2,2,0),(0,2,3,4,5,6,6)),m**2*n*e)
    same(eq[0],r**6+1)
    same(eq[1].diff(h),6*r**5)
    same(eq[2],k*(21*e+q*r**3+2*r))
    same(eq[3],k*(28*e+r))
    assert eq[4:,:].jacobian((U,M,N))==-3*v**2*sp.eye(3)
    e0 = -r/28
    q0 = sp.solve(eq[2].subs(e,e0),q)[0]
    same(q0/e0,35/r**3)


def exceptional_orders():
    for j in (1,2):
        eq,report = build('rational bridge',
            (2+j,5+2*j,6+2*j,1,4+j,15+5*j,18+6*j,24+6*j),
            (0,6+2*j,9+3*j,12+4*j,15+5*j,18+6*j,24+6*j))
        A,B = (sp.cancel(eq[i]/(k*r)) for i in (2,3))
        same(A.subs(q,z*p*d)/(p*d),r**2*d*z+2*p+2*p*z)
        same(B.subs(q,z*p*d)/(p*d)**2,z**2+4*z+1)
        assert report['pole_audit']['minima']==dict(old_0=20+5*j,old_1=19+5*j,K3=20+4*j,coordinate=8+3*j)
    eq,report = build('quotient bridge',(4,9,9,1,5,22,26,30),
                      (0,9,14,18,22,26,30))
    D = -r*p**2/28
    same(eq[3].subs(d,D),0)
    same(eq[2].diff(q),k*d*r**3)
    assert sp.factor(eq[3].diff(d).subs(d,D))!=0
    assert report['pole_audit']['minima']==dict(old_0=26,old_1=26,K3=27,coordinate=15)


if __name__ == '__main__':
    central_component()
    genus10_attachment(True)
    genus10_attachment(False)
    repeated_axis()
    rational_overlap()
    quotient_overlap()
    exceptional_orders()
    print('PASS: central rational component, four genus-ten sheets, two rational overlaps and the d-axis quotient overlap.')
